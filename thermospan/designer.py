"""Locus-level IS621 bridge RNA guide design over frozen v1.0.0 weights."""

from __future__ import annotations

import math
import pathlib
import re
from typing import Any

import numpy as np

from .scanner import _read_fasta_seqs
from .scorer import (
    DEV_RIGHT_SLOPE,
    FEATURE_NAMES,
    WT_DONOR,
    calc_ddg_p12_14,
    compute_features,
    load_frozen_models,
    make_canonical_brna177,
    rc,
)

SCOPE_NOTE = (
    "ThermoSpan accepts any bacterial genome FASTA, but empirical validation is currently "
    "limited to Escherichia coli (mesophilic ~37 C IS621 insertion physics); non-E. coli "
    "bacterial hosts are scored zero-shot and remain unbenchmarked."
)

_FLANK_L = "GTACGATCGGGTACGAT"  # 17 nt
_FLANK_R = "CCGATCGATGCCGATCG"  # 17 nt
_MAX_CHUNK = 60_000
_FOLD_DG_OPEN_IDX = FEATURE_NAMES.index("fold_dg_open_both")
_VALID_BASES = {"A", "C", "G", "T"}


def _guide_warnings(loop11: str, dg_open_both: float) -> list[str]:
    warns: list[str] = []
    if dg_open_both > 8.0:
        warns.append("HIGH_FOLD_OCCLUSION")
    if "TTTT" in loop11 or "AAAA" in loop11:
        warns.append("HOMOPOLYMER_4_POLYU_RISK")
    if loop11[7:9] != "CT":
        warns.append("NON_CT_CORE")
    return warns


def parse_region(region: str, contigs: list[tuple[str, str]]) -> tuple[str, int, int]:
    """Parse 1-based inclusive 'contig:start-end' (or 'start-end' for single-contig FASTA) into (contig, start0, end0)."""
    text = region.strip()
    if ":" in text:
        contig_q, span = text.rsplit(":", 1)
    elif len(contigs) == 1:
        contig_q, span = contigs[0][0], text
    else:
        raise ValueError(f"Region '{region}' must include 'contig:start-end' for multi-contig FASTA.")
    m = re.fullmatch(r"(\d[\d,]*)\s*[-:]\s*(\d[\d,]*)", span.strip())
    if not m:
        raise ValueError(f"Invalid coordinate span in region '{region}'; expected 'contig:start-end'.")
    start1 = int(m.group(1).replace(",", ""))
    end1 = int(m.group(2).replace(",", ""))
    contig_map = {name: seq for name, seq in contigs}
    if contig_q not in contig_map:
        raise ValueError(f"Contig '{contig_q}' not found in FASTA (available: {', '.join(contig_map)}).")
    c_len = len(contig_map[contig_q])
    if start1 < 1 or end1 < start1 or end1 > c_len:
        raise ValueError(f"Region {contig_q}:{start1}-{end1} out of bounds for contig length {c_len}.")
    return contig_q, start1 - 1, end1


def _enumerate_ct_sites(
    contig: str,
    gseq: str,
    start0: int | None = None,
    end0: int | None = None,
    extended_14bp: bool = False,
) -> list[dict[str, Any]]:
    """Enumerate valid CT-core 11/14/31-mer recognition sites using scanner strand geometry."""
    gn = len(gseq)
    lo0 = 0 if start0 is None else max(0, start0)
    hi0 = gn if end0 is None else min(gn, end0)
    sites: list[dict[str, Any]] = []

    idx = gseq.find("CT", max(17, lo0))
    while idx != -1 and idx + 2 <= hi0 and idx + 14 <= gn:
        s31 = gseq[idx - 17 : idx + 14]
        if set(s31) <= _VALID_BASES:
            sites.append({
                "contig": contig,
                "start": idx - 6,
                "end": (idx + 7) if extended_14bp else (idx + 4),
                "core_start": idx + 1,
                "core_start0": idx,
                "strand": "+",
                "s11": gseq[idx - 7 : idx + 4],
                "s14": gseq[idx - 7 : idx + 7],
                "s31": s31,
            })
        idx = gseq.find("CT", idx + 1)

    idx = gseq.find("AG", max(12, lo0))
    while idx != -1 and idx + 2 <= hi0 and idx + 19 <= gn:
        s31 = rc(gseq[idx - 12 : idx + 19])
        if set(s31) <= _VALID_BASES:
            sites.append({
                "contig": contig,
                "start": (idx - 4) if extended_14bp else (idx - 1),
                "end": idx + 9,
                "core_start": idx + 1,
                "core_start0": idx,
                "strand": "-",
                "s11": rc(gseq[idx - 2 : idx + 9]),
                "s14": rc(gseq[idx - 5 : idx + 9]),
                "s31": s31,
            })
        idx = gseq.find("AG", idx + 1)

    sites.sort(key=lambda r: (r["core_start0"], r["strand"]))
    return sites


def _score_records_chunked(
    scorer: Any,
    recs: list[tuple[str, str, str, str]],
    mode: str,
    workers: int,
) -> np.ndarray:
    """Score arbitrary-length record lists in bounded chunks via frozen HeroScorer."""
    etas: list[np.ndarray] = []
    for off in range(0, len(recs), _MAX_CHUNK):
        Xa = compute_features(recs[off : off + _MAX_CHUNK], mode, workers=workers)
        _, eta = scorer.predict_batch(Xa)
        etas.append(eta)
    return np.concatenate(etas) if etas else np.empty(0, dtype=np.float64)


def _locate_target_seq(target_seq: str, contigs: list[tuple[str, str]]) -> tuple[str, int, int, bool]:
    t_up = target_seq.strip().upper()
    if not t_up or not (set(t_up) <= _VALID_BASES):
        raise ValueError("--target-seq must be a non-empty A/C/G/T DNA sequence.")
    t_rc = rc(t_up)
    for name, seq in contigs:
        pos = seq.find(t_up)
        if pos != -1:
            return name, pos, pos + len(t_up), True
        pos_rc = seq.find(t_rc)
        if pos_rc != -1:
            return name, pos_rc, pos_rc + len(t_rc), True
    return "target_seq", 0, len(t_up), False


def _pareto_mask(points: list[tuple[float, float]]) -> list[bool]:
    """Return True for non-dominated points maximising both coordinates."""
    n = len(points)
    out = [True] * n
    for i in range(n):
        xi, yi = points[i]
        for j in range(n):
            if i == j:
                continue
            xj, yj = points[j]
            if xj >= xi and yj >= yi and (xj > xi or yj > yi):
                out[i] = False
                break
    return out


def design_guides(
    contigs: list[tuple[str, str]],
    region: str | None = None,
    target_seq: str | None = None,
    dbl14: str = "ACAGTATCTTGTAT",
    extended_14bp: bool = False,
    top_on_target: int = 25,
    top_k: int = 10,
    max_hamming: int = 4,
    workers: int = 4,
) -> dict[str, Any]:
    """Enumerate locus CT-core sites, score on-target efficiency, and triage full-genome TBL+DBL off-targets."""
    if bool(region) == bool(target_seq):
        raise ValueError("Provide exactly one of 'region' or 'target_seq'.")
    if not contigs:
        raise ValueError("Genome FASTA contains no sequences.")

    norm_contigs = [(name, seq.upper()) for name, seq in contigs]
    contig_dict = dict(norm_contigs)
    dbl14_up = dbl14.strip().upper()
    dbl11 = dbl14_up[:11]
    if len(dbl11) != 11 or not (set(dbl11) <= _VALID_BASES):
        raise ValueError("dbl14 must contain at least 11 valid A/C/G/T bases.")
    if extended_14bp and (len(dbl14_up) < 14 or not (set(dbl14_up[:14]) <= _VALID_BASES)):
        raise ValueError("dbl14 must contain 14 valid A/C/G/T bases when extended_14bp=True.")
    dbl14_up = dbl14_up[:14] if extended_14bp else dbl14_up[:11]

    if region is not None:
        loc_contig, start0, end0 = parse_region(region, norm_contigs)
        in_fasta = True
        loc_sites = _enumerate_ct_sites(loc_contig, contig_dict[loc_contig], start0, end0, extended_14bp=extended_14bp)
    else:
        assert target_seq is not None
        loc_contig, start0, end0, in_fasta = _locate_target_seq(target_seq, norm_contigs)
        if in_fasta:
            loc_sites = _enumerate_ct_sites(loc_contig, contig_dict[loc_contig], start0, end0, extended_14bp=extended_14bp)
        else:
            t_up = target_seq.strip().upper()
            padded = _FLANK_L + t_up + _FLANK_R
            raw_sites = _enumerate_ct_sites(loc_contig, padded, len(_FLANK_L), len(_FLANK_L) + len(t_up), extended_14bp=extended_14bp)
            shift = len(_FLANK_L)
            for s in raw_sites:
                s["start"] -= shift
                s["end"] -= shift
                s["core_start"] -= shift
                s["core_start0"] -= shift
            loc_sites = raw_sites

    all_sites: list[dict[str, Any]] = []
    for c_name, c_seq in norm_contigs:
        all_sites.extend(_enumerate_ct_sites(c_name, c_seq, extended_14bp=extended_14bp))

    if not loc_sites:
        return {
            "locus": region if region is not None else f"{loc_contig}:1-{len(target_seq.strip()) if target_seq else 0}",
            "in_fasta": in_fasta,
            "n_locus_candidates": 0,
            "n_scanned_candidates": 0,
            "n_genome_ct_sites": len(all_sites),
            "extended_14bp": extended_14bp,
            "scope_note": SCOPE_NOTE,
            "candidates": [],
        }

    models = load_frozen_models()
    target_scorer = models["target_hero"]
    donor_scorer = models["donor_hero"]

    on_recs = [(s["s11"], s["s11"], make_canonical_brna177(s["s11"], dbl11), s["s31"]) for s in loc_sites]
    Xa_on = compute_features(on_recs, "target", workers=workers)
    mu_on, eta_on = target_scorer.predict_batch(Xa_on)

    scored_loc: list[dict[str, Any]] = []
    for i, s in enumerate(loc_sites):
        prog14 = s["s14"] if extended_14bp else s["s11"]
        eta_val = float(eta_on[i])
        if extended_14bp:
            eta_val += DEV_RIGHT_SLOPE["target"] * calc_ddg_p12_14(prog14, s["s14"])
        dg_open = float(Xa_on[i, _FOLD_DG_OPEN_IDX])
        scored_loc.append({
            "contig": s["contig"],
            "start": s["start"],
            "end": s["end"],
            "core_start": s["core_start"],
            "core_start0": s["core_start0"],
            "strand": s["strand"],
            "tbl11": s["s11"],
            "tbl14": s["s14"],
            "s31": s["s31"],
            "brna177": on_recs[i][2],
            "pred_log10_cpm_plus1": float(mu_on[i]),
            "on_target_eta": eta_val,
            "fold_dg_open_both": dg_open,
            "warnings": _guide_warnings(s["s11"], dg_open),
        })

    scored_loc.sort(key=lambda r: (-r["pred_log10_cpm_plus1"], -r["on_target_eta"]))
    pool = scored_loc[:max(1, top_on_target)]

    if all_sites:
        s11_bytes = b"".join(s["s11"].encode("ascii") for s in all_sites)
        site_mat = np.frombuffer(s11_bytes, dtype=np.uint8).reshape(len(all_sites), 11)
        d_q = np.frombuffer(dbl11.encode("ascii"), dtype=np.uint8)
        dbl_mask = np.count_nonzero(site_mat != d_q, axis=1) <= max_hamming
        dbl_indices = np.flatnonzero(dbl_mask)
    else:
        site_mat = np.empty((0, 11), dtype=np.uint8)
        dbl_indices = np.empty(0, dtype=np.int64)

    for c in pool:
        self_coord = (c["contig"], c["strand"], c["core_start0"]) if in_fasta else None
        if len(all_sites) > 0:
            t_q = np.frombuffer(c["tbl11"].encode("ascii"), dtype=np.uint8)
            tbl_idx = np.flatnonzero(np.count_nonzero(site_mat != t_q, axis=1) <= max_hamming)
        else:
            tbl_idx = np.empty(0, dtype=np.int64)

        t_sites = []
        for idx in tbl_idx:
            st = all_sites[int(idx)]
            if self_coord is not None:
                if (st["contig"], st["strand"], st["core_start0"]) == self_coord:
                    continue
            else:
                if (extended_14bp and st["s14"] == c["tbl14"]) or (not extended_14bp and st["s11"] == c["tbl11"]):
                    continue
            t_sites.append(st)

        if t_sites:
            t_recs = [(st["s11"], c["tbl11"], c["brna177"], st["s31"]) for st in t_sites]
            t_etas = _score_records_chunked(target_scorer, t_recs, "target", workers)
            if extended_14bp:
                t_adj = np.array([DEV_RIGHT_SLOPE["target"] * calc_ddg_p12_14(c["tbl14"], st["s14"]) for st in t_sites], dtype=np.float64)
                t_etas = t_etas + t_adj
            max_tbl = float(np.max(t_etas))
            margin: float | None = float(c["on_target_eta"] - max_tbl)
        else:
            max_tbl = None
            margin = None

        d_sites = []
        for idx in dbl_indices:
            st = all_sites[int(idx)]
            if self_coord is not None and (st["contig"], st["strand"], st["core_start0"]) == self_coord:
                continue
            d_sites.append(st)

        if d_sites:
            d_recs = [(st["s11"], dbl11, c["brna177"], st["s31"]) for st in d_sites]
            d_etas = _score_records_chunked(donor_scorer, d_recs, "donor", workers)
            if extended_14bp:
                d_adj = np.array([DEV_RIGHT_SLOPE["donor"] * calc_ddg_p12_14(dbl14_up, st["s14"]) for st in d_sites], dtype=np.float64)
                d_etas = d_etas + d_adj
            max_dbl = float(np.max(d_etas))
        else:
            max_dbl = None

        c["max_tbl_offtarget_eta"] = max_tbl
        c["tbl_safety_margin"] = margin
        c["n_tbl_offtargets"] = len(t_sites)
        c["max_dbl_offtarget_eta"] = max_dbl
        c["n_dbl_offtargets"] = len(d_sites)

    pts = [
        (c["on_target_eta"], math.inf if c["tbl_safety_margin"] is None else c["tbl_safety_margin"])
        for c in pool
    ]
    pmask = _pareto_mask(pts)
    for c, pflag in zip(pool, pmask):
        c["pareto_optimal"] = pflag
        c.pop("s31", None)
        c.pop("brna177", None)
        c.pop("core_start0", None)

    pool.sort(
        key=lambda c: (
            not c["pareto_optimal"],
            -c["pred_log10_cpm_plus1"],
            -(math.inf if c["tbl_safety_margin"] is None else c["tbl_safety_margin"]),
        )
    )
    out_cands = pool[:max(1, top_k)] if top_k > 0 else pool
    return {
        "locus": region if region is not None else f"{loc_contig}:{start0 + 1}-{end0}",
        "in_fasta": in_fasta,
        "n_locus_candidates": len(loc_sites),
        "n_scanned_candidates": len(pool),
        "n_genome_ct_sites": len(all_sites),
        "extended_14bp": extended_14bp,
        "scope_note": SCOPE_NOTE,
        "candidates": out_cands,
    }


def design_guides_fasta(fasta_path: str | pathlib.Path, **kwargs: Any) -> dict[str, Any]:
    """Load genome FASTA and run locus-level bridge RNA design."""
    contigs = _read_fasta_seqs(pathlib.Path(fasta_path))
    return design_guides(contigs, **kwargs)


def format_design_tsv(result: dict[str, Any]) -> str:
    """Format design_guides output as a transparent tab-separated table."""
    cols = [
        "contig", "start", "end", "core_start", "strand", "tbl11", "tbl14",
        "pred_log10_cpm_plus1", "on_target_eta", "fold_dg_open_both",
        "max_tbl_offtarget_eta", "tbl_safety_margin", "n_tbl_offtargets",
        "max_dbl_offtarget_eta", "n_dbl_offtargets", "warnings", "pareto_optimal",
    ]
    lines = ["\t".join(cols)]
    for c in result["candidates"]:
        def _fmt(v: float | None) -> str:
            return "NA" if v is None else f"{v:.4f}"

        row = [
            str(c["contig"]), str(c["start"]), str(c["end"]), str(c["core_start"]), str(c["strand"]),
            str(c["tbl11"]), str(c["tbl14"]),
            f"{c['pred_log10_cpm_plus1']:.4f}", f"{c['on_target_eta']:.4f}", f"{c['fold_dg_open_both']:.4f}",
            _fmt(c["max_tbl_offtarget_eta"]), _fmt(c["tbl_safety_margin"]), str(c["n_tbl_offtargets"]),
            _fmt(c["max_dbl_offtarget_eta"]), str(c["n_dbl_offtargets"]),
            ",".join(c["warnings"]) if c["warnings"] else "NONE",
            "true" if c["pareto_optimal"] else "false",
        ]
        lines.append("\t".join(row))
    return "\n".join(lines)
