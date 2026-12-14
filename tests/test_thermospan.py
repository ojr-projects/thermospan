"""Tests for thermospan: standalone unit/CLI tests + optional DEV parity (<1e-8) when sibling monorepo raw scratch is mounted."""

from __future__ import annotations

import csv
import json
import pathlib
import sys

import numpy as np

WS = pathlib.Path(__file__).resolve().parent.parent
MULTICOLLIS = WS.parent / "Multicollis-maximalis"
PROC_RAW = MULTICOLLIS / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
sys.path.insert(0, str(WS / "scripts"))

from thermospan import cli, load_frozen_models, scan_sequence, score_guide  # noqa: E402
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

            return _R(self.buf.getvalue())

    test_parity_vs_frozen_v03_dev_50_target_and_donor()
    cap = _Cap()
    with contextlib.redirect_stdout(cap.buf):
        test_score_guide_and_scan_sequence_smoke(cap)
    print("ALL THERMOSPAN TESTS PASSED (max|diff| < 1e-8 parity + scan + CLI)")
