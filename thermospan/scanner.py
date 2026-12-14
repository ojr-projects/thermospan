"""Two-channel (TBL target-arm + DBL half-match) bacterial genome scanner."""

from __future__ import annotations

import pathlib
from typing import Any

from .scorer import DEV_RIGHT_SLOPE, WT_DONOR, calc_ddg_p12_14, compute_features, load_frozen_models, make_canonical_brna177, rc


def _read_fasta_seqs(path: pathlib.Path) -> list[tuple[str, str]]:
    seqs, header, chunks = [], "seq1", []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s: continue
        if s.startswith(">"):
            if chunks: seqs.append((header, "".join(chunks).upper()))
            header, chunks = s[1:].split()[0], []
        else:
            chunks.append(s)
    if chunks: seqs.append((header, "".join(chunks).upper()))
    return seqs


def scan_sequence(
    genome_seq: str,
    tbl14: str,
    dbl14: str = "ACAGTATCTTGTAT",
    core: str = "CT",
    max_hamming: int = 4,
    workers: int = 4,
    extended_14bp: bool = False,
    top_k: int = 50,
    exclude_exact_tbl11: bool = False,
) -> dict[str, Any]:
    gseq = genome_seq.upper()
    gn = len(gseq)
    tbl14, dbl14, core = tbl14.upper(), dbl14.upper(), core.upper()
    tbl11, dbl11, core_rc = tbl14[:11], dbl14[:11], rc(core)
    brna177 = make_canonical_brna177(tbl11, dbl11)
    sites = []
    idx = gseq.find(core, 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = gseq[idx - 17 : idx + 14]
        if "N" not in s31 and set(s31) <= {"A", "C", "G", "T"}:
            sites.append((gseq[idx - 7 : idx + 4], gseq[idx - 7 : idx + 7], s31, "+", idx))
        idx = gseq.find(core, idx + 1)
    idx = gseq.find(core_rc, 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = rc(gseq[idx - 12 : idx + 19])
        if "N" not in s31 and set(s31) <= {"A", "C", "G", "T"}:
            sites.append((rc(gseq[idx - 2 : idx + 9]), rc(gseq[idx - 5 : idx + 9]), s31, "-", idx))
        idx = gseq.find(core_rc, idx + 1)

    t_cands, d_cands = [], []
    for s11, s14, s31, st, cor in sites:
        if s14 == tbl14 or ((exclude_exact_tbl11 or len(tbl14) == 11) and s11 == tbl11):
            continue
        ht = sum(s11[k] != tbl11[k] for k in range(11))
        hd = sum(s11[k] != dbl11[k] for k in range(11))
        if ht <= max_hamming: t_cands.append({"s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor, "h": ht})
        if hd <= max_hamming: d_cands.append({"s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor, "h": hd})

    models = load_frozen_models()
    def _rank(cands: list[dict], prog14: str, prog11: str, mode: str) -> list[dict]:
        if not cands: return []
        recs = [(c["s11"], prog11, brna177, c["s31"]) for c in cands]
        Xa = compute_features(recs, mode, workers=workers)
        mu, eta = models[f"{mode}_hero"].predict_batch(Xa)
        for i, c in enumerate(cands):
            sc = float(eta[i])
            if extended_14bp and len(prog14) == 14:
                sc += DEV_RIGHT_SLOPE[mode] * calc_ddg_p12_14(prog14, c["s14"])
            c.pop("s31", None)
            c["mu"] = float(mu[i]); c["score"] = sc
        cands.sort(key=lambda x: -x["score"])
        return cands[:top_k]

    return {
        "n_ct_sites": len(sites),
        "n_tbl_candidates": len(t_cands),
        "n_dbl_candidates": len(d_cands),
        "tbl_top": _rank(t_cands, tbl14, tbl11, "target"),
        "dbl_top": _rank(d_cands, dbl14, dbl11, "donor"),
    }


def scan_fasta(fasta_path: str | pathlib.Path, **kwargs: Any) -> dict[str, Any]:
    seqs = _read_fasta_seqs(pathlib.Path(fasta_path))
    if len(seqs) == 1:
        res = scan_sequence(seqs[0][1], **kwargs)
        res["contig"] = seqs[0][0]
        return res
    return {"contigs": {name: scan_sequence(seq, **kwargs) for name, seq in seqs}}
