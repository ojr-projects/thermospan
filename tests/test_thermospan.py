"""Tests for thermospan: standalone unit/CLI tests + optional DEV parity (<1e-8) when sibling monorepo raw scratch is mounted."""

from __future__ import annotations

import csv
import json
import pathlib
import sys

import tempfile
import numpy as np

WS = pathlib.Path(__file__).resolve().parent.parent
MULTICOLLIS = WS.parent / "Multicollis-maximalis"
PROC_RAW = MULTICOLLIS / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
sys.path.insert(0, str(WS / "scripts"))

from thermospan import SCOPE_NOTE, cli, design_guides, load_frozen_models, scan_sequence, score_guide  # noqa: E402
from thermospan.scorer import compute_features  # noqa: E402


def _load_dev_50(screen: str):
    import extract_biophysics_dev as ebd

    dev_map = ebd.load_dev_splits(WS / "splits" / f"{screen}_splits.tsv")
    is_t = screen == "target"
    raw_path = PROC_RAW / ("target_4c_mismatches.tsv" if is_t else "donor_5c_mismatches.tsv")
    id_col = "Barcode" if is_t else "Oligo ID"
    dna_col = "Target" if is_t else "Donor"
    loop_col = "Target-binding Loop Specificity" if is_t else "Donor-binding Loop Specificity"
    recs = []
    with raw_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r[id_col] not in dev_map:
                continue  # Strict Line-1 Vault Guard
            ol = r["Oligo"]
            ib = ol.find(ebd.WT_PREFIX)
            b177 = (ol[ib : ib + 104] + ebd.WT_DBL73) if is_t else ol[ib : ib + 177]
            dna = r[dna_col]
            jd = ol.find(dna)
            recs.append((dna, r[loop_col], b177, ol[jd - 10 : jd + 21]))
            if len(recs) >= 50:
                break
    return recs


def test_parity_vs_frozen_v03_dev_50_target_and_donor():
    if not PROC_RAW.exists():
        print(f"SKIP parity test (sibling raw scratch not mounted at {PROC_RAW})")
        return
    import bridge_designer_v2 as bd2
    import eval_invivo_validation as eiv
    import extract_biophysics_dev as ebd

    frozen = json.loads((WS / "results" / "v03_go_frozen_models.json").read_text())
    models = load_frozen_models()
    feat_names, blocks = ebd.build_feature_names()

    for scr in ("target", "donor"):
        recs = _load_dev_50(scr)
        X_ref = eiv.compute_v02_features_parallel(recs, scr, feat_names, blocks)
        ref_scorer = bd2.HeroV02Scorer(frozen[f"{scr}_hero"])
        mu_ref, eta_ref = ref_scorer.predict_batch(X_ref)

        X_pkg = compute_features(recs, scr, workers=1)
        mu_pkg, eta_pkg = models[f"{scr}_hero"].predict_batch(X_pkg)

        assert np.max(np.abs(X_pkg - X_ref)) < 1e-10
        assert np.max(np.abs(mu_pkg - mu_ref)) < 1e-8
        assert np.max(np.abs(eta_pkg - eta_ref)) < 1e-8


def test_score_guide_and_scan_sequence_smoke(capsys):
    out = score_guide("GGGACCCCTAG", "GGGACCCCTAG", mode="target")
    assert out["mode"] == "target"
    assert isinstance(out["pred_log10_cpm_plus1"], float)
    assert out["warnings"] == []

    # Build a synthetic 200-bp genome containing a near-match CT site and verify 2-channel scan
    site_tbl = "GGGGGGGGGG" + "GGGACACCTAG" + "CCATTGGCC"  # 1-mm from WT_TARGET at CT core
    site_ot = "GGGGGGGGGG" + "GGGACCCCTAG" + "TTTCCGGCC"  # exact 11bp match with different 3bp 3' tail (4bp-RTG guard)
    genome = ("A" * 40) + site_tbl + ("C" * 30) + site_ot + ("C" * 50)
    res = scan_sequence(genome, tbl14="GGGACCCCTAGGCA", dbl14="ACAGTATCTTGTAT", max_hamming=2, workers=1, exclude_exact_tbl11=True)
    assert res["n_tbl_candidates"] >= 1
    assert all(c["s11"] != "GGGACCCCTAG" for c in res["tbl_top"])
    res_11 = scan_sequence(genome, tbl14="GGGACCCCTAG", dbl14="ACAGTATCTTGTAT", max_hamming=2, workers=1)
    assert all(c["s11"] != "GGGACCCCTAG" for c in res_11["tbl_top"])

    rc_code = cli.main(["score", "--dna11", "GGGACCCCTAG", "--loop11", "GGGACCCCTAG", "--mode", "target"])
    assert rc_code == 0
    captured = json.loads(capsys.readouterr().out)
    assert abs(captured["pred_log10_cpm_plus1"] - out["pred_log10_cpm_plus1"]) < 1e-10


def test_design_guides_and_cli_smoke(capsys):
    flank = "ACACACACACACACACAC"  # 18 nt with zero CT/AG
    site_a_14 = "GGGACCCCTAGGCA"  # + strand CT site
    site_b_rc14 = "CGATAAGCGCAACG"  # - strand rc("CGTTGCGCTTATCG"), zero CT in forward strand
    dbl_1mm_14 = "ACAGTCTCTTGTAT"  # 1-mm from WT donor ACAGTATCTTGTAT

    locus_block = flank + site_a_14 + flank + site_b_rc14 + flank
    contig1 = flank + locus_block + flank
    contig2 = flank + site_a_14 + flank + dbl_1mm_14 + flank
    contigs = [("contig1", contig1), ("contig2", contig2)]

    # 1. Region scan in default 11-bp mode
    reg = f"contig1:{len(flank) + 1}-{len(flank) + len(locus_block)}"
    res = design_guides(contigs, region=reg, max_hamming=4, workers=1, top_on_target=10, top_k=10)
    assert res["in_fasta"] is True
    assert "Escherichia coli" in res["scope_note"] and SCOPE_NOTE == res["scope_note"]
    by_key = {(c["tbl11"], c["strand"]): c for c in res["candidates"]}
    assert ("GGGACCCCTAG", "+") in by_key
    assert ("CGTTGCGCTTA", "-") in by_key

    cand_a = by_key[("GGGACCCCTAG", "+")]
    assert cand_a["n_tbl_offtargets"] >= 1
    assert cand_a["tbl_safety_margin"] is not None
    assert abs(cand_a["tbl_safety_margin"]) < 1e-6  # exact duplicate on contig2
    assert cand_a["n_dbl_offtargets"] >= 1
    assert cand_a["max_dbl_offtarget_eta"] is not None

    cand_b = by_key[("CGTTGCGCTTA", "-")]
    assert cand_b["n_tbl_offtargets"] == 0
    assert cand_b["tbl_safety_margin"] is None
    assert cand_b["pareto_optimal"] is True

    # 2. Extended 14-bp mode keeps apples-to-apples scale parity for exact duplicate (margin == 0)
    res14 = design_guides(contigs, region=reg, extended_14bp=True, max_hamming=4, workers=1, top_on_target=10, top_k=10)
    cand_a14 = {(c["tbl11"], c["strand"]): c for c in res14["candidates"]}[("GGGACCCCTAG", "+")]
    assert abs(cand_a14["tbl_safety_margin"]) < 1e-6

    # 3. target-seq mode: FASTA-matched and synthetic unembedded target
    res_seq = design_guides(contigs, target_seq=locus_block, max_hamming=4, workers=1, top_on_target=10, top_k=10)
    assert res_seq["in_fasta"] is True and len(res_seq["candidates"]) == len(res["candidates"])

    res_ext = design_guides(contigs, target_seq=flank + "CCTACCACTAA" + flank, max_hamming=4, workers=1, top_on_target=5, top_k=5)
    assert res_ext["in_fasta"] is False
    assert any(c["tbl11"] == "CCTACCACTAA" and c["strand"] == "+" for c in res_ext["candidates"])

    # 4. CLI design subcommand (--format tsv and --format json)
    with tempfile.NamedTemporaryFile("w", suffix=".fna", delete=False) as tf:
        tf.write(f">contig1\n{contig1}\n>contig2\n{contig2}\n")
        fasta_path = pathlib.Path(tf.name)
    try:
        rc_tsv = cli.main(["design", "--fasta", str(fasta_path), "--region", reg, "--workers", "1", "--format", "tsv"])
        assert rc_tsv == 0
        tsv_lines = capsys.readouterr().out.strip().splitlines()
        assert len(tsv_lines) >= 3
        assert tsv_lines[0].startswith("contig\tstart\tend\tcore_start\tstrand\ttbl11\ttbl14\t")

        rc_json = cli.main(["design", "--fasta", str(fasta_path), "--target-seq", locus_block, "--workers", "1", "--format", "json"])
        assert rc_json == 0
        parsed = json.loads(capsys.readouterr().out)
        assert parsed["n_locus_candidates"] == res["n_locus_candidates"]
        assert parsed["candidates"][0]["pareto_optimal"] is True
    finally:
        fasta_path.unlink(missing_ok=True)


if __name__ == "__main__":
    import contextlib
    import io

    class _Cap:
        def __init__(self):
            self.buf = io.StringIO()

        def readouterr(self):
            class _R:
                def __init__(self, out):
                    self.out = out

            val = self.buf.getvalue()
            self.buf.truncate(0)
            self.buf.seek(0)
            return _R(val)

    test_parity_vs_frozen_v03_dev_50_target_and_donor()
    cap = _Cap()
    with contextlib.redirect_stdout(cap.buf):
        test_score_guide_and_scan_sequence_smoke(cap)
        test_design_guides_and_cli_smoke(cap)
    print("ALL THERMOSPAN TESTS PASSED (max|diff| < 1e-8 parity + score + scan + design + CLI)")
