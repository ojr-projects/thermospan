#!/usr/bin/env python3
"""Zero-Shot In Vivo External Validation for 11_bridge_rna_biophysics (v0.3 Hardened).

Resolves AUDIT 1A [T11-S3c], [T11-S5b] & AUDIT 1B [T11-D1], [T11-D2a], [T11-D2b]:
  1. Strictly outcome-blind candidate universes (`CT & h_tbl <= 4` for TBL channel;
     `CT & h_dbl <= 4` for DBL half-match channel) with ZERO `or er is not None` injection.
  2. Reports BOTH candidate-pool AUPRC/AUROC/Top-K AND total-recall-adjusted AUPRC
     (assigning `score = -1e9` to out-of-filter empirical positives so recall is strictly penalized).
  3. Decomposed two-channel evaluation (`[T11-D2b]`):
       - Channel 1 (TBL): ranks target-arm genomic off-targets
       - Channel 2 (DBL Half-Match, Xie et al. 2026): ranks donor-arm half-match insertions
  4. Adds `BridgeEvaluator` leading-11-mer Levenshtein (`kmer_length=11`) & full-14-mer Levenshtein
     (`[T11-D1]`), plus unfitted `CRISPRoff`-adapted physical `-dG_phys` (`[T11-D2a]`).
  5. Discloses 177-nt bRNA/ebRNA proxy for 280-nt tbRNA/tebRNA in Guo et al. (2026) MOESM5/MOESM6.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import time
import zipfile
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

WS = pathlib.Path("/home/oliver/code/Multicollis-maximalis/workspaces/11_bridge_rna_biophysics")
sys.path.insert(0, str(WS / "scripts"))
import extract_biophysics_dev as ebd  # noqa: E402
import bridge_designer_v2 as bd2  # noqa: E402
import field_baselines_lib as fbl  # noqa: E402

REPO = pathlib.Path("/home/oliver/code/Multicollis-maximalis")
RAW_THIS = REPO / "scratch" / "11_bridge_rna_biophysics" / "raw"
PROC_CLD = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
PROC_THIS = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"


def rc(s: str) -> str:
    return bd2.rc(s)


def levenshtein(a: str, b: str) -> int:
    return fbl.levenshtein(a, b)


def compute_v02_features_parallel(
    records: list[tuple[str, str, str, str]],
    screen: str,
    feat_names: list[str],
    blocks: dict[str, list[int]],
) -> np.ndarray:
    """Parallel ViennaRNA + exact v0.2 388-col augmented matrix computation (383 base + 5 nonlinear)."""
    uniq_brna = sorted({r[2] for r in records})
    uniq_dna31 = sorted({r[3] for r in records})

    brna_cache: dict[str, list[float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, feats in ex.map(ebd._fold_brna_task, [(b, screen) for b in uniq_brna], chunksize=16):
            brna_cache[seq] = feats

    dna_cache: dict[str, list[float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, feats in ex.map(ebd._fold_dna31_task, uniq_dna31, chunksize=128):
            dna_cache[seq] = feats

    dinuc_idx = {di: idx for idx, di in enumerate(ebd.DINUCS_16)}
    p6p7_idx = {di: idx for idx, di in enumerate(ebd.DINUCS_16[:-1])}
    is_target = screen == "target"
    wt_dna = ebd.WT_TARGET if is_target else ebd.WT_DONOR
    partner_p6p7 = ebd.WT_DONOR[5:7] if is_target else ebd.WT_TARGET[5:7]

    n = len(records)
    nf = len(feat_names)
    X_base = np.zeros((n, nf), dtype=np.float64)

    off_b54 = blocks["B_54"][0]
    off_c = blocks["F_CTRL"][0]
    off_f = blocks["F_FOLD"][0]
    off_r = blocks["F_RLOOP"][0]
    off_h = blocks["F_HSG"][0]
    off_m = blocks["F_MM16"][0]
    mm_flank_offset = off_m + 12 + 9 * 12

    for i, (dna, loop, brna_177, dna31) in enumerate(records):
        row = X_base[i]
        for g, pos in enumerate(ebd.PROG_POS):
            db, lb = dna[pos], loop[pos]
            o = off_b54 + g * 6
            if db != lb:
                row[o + 0] = 1.0
            if (db == "G" and lb == "A") or (db == "T" and lb == "C"):
                row[o + 1] = 1.0
            if (db in ("A", "G")) and (lb in ("T", "C")):
                row[o + 2] = 1.0
            if db == "A":
                row[o + 3] = 1.0
            elif db == "C":
                row[o + 4] = 1.0
            elif db == "G":
                row[o + 5] = 1.0

        loop9 = "".join(loop[pos] for pos in ebd.PROG_POS)
        mh, pA4, pC4, pG4, pT4 = ebd.max_homopolymer(loop)
        pm10, pm35 = ebd.promoter_score(dna31)
        for idx_c, v in enumerate([
            sum(b in ("G", "C") for b in loop9) / 9.0,
            sum(b in ("G", "C") for b in loop[:7]) / 7.0,
            sum(b in ("G", "C") for b in loop[9:11]) / 2.0,
            float(mh) / 11.0, float(pA4), float(pC4), float(pG4), float(pT4),
            sum(dna[k] != wt_dna[k] for k in ebd.PROG_POS) / 9.0,
            sum(loop[k] != wt_dna[k] for k in ebd.PROG_POS) / 9.0,
            pm10, pm35,
        ]):
            row[off_c + idx_c] = v

        for idx_f, v in enumerate(brna_cache[brna_177] + dna_cache[dna31]):
            row[off_f + idx_f] = v

        left_rna = loop[:9]
        right_rna = ebd.revcomp(loop[7:11])
        dg_rna_l = ebd.calc_rnadna_dg(left_rna)
        dg_rna_r = ebd.calc_rnadna_dg(right_rna)
        dg_dna_l = ebd.calc_dnadna_dg(dna[:9])
        dg_dna_r = ebd.calc_dnadna_dg(dna[7:11])
        ddg_l = dg_rna_l - dg_dna_l
        ddg_r = dg_rna_r - dg_dna_r
        for idx_r, v in enumerate([
            dg_rna_l, dg_rna_r, dg_rna_l + dg_rna_r,
            dg_dna_l, dg_dna_r, dg_dna_l + dg_dna_r,
            ddg_l, ddg_r, ddg_l + ddg_r, dg_rna_l - dg_rna_r,
        ]):
            row[off_r + idx_r] = v
        steps_rna = [left_rna[k:k+2] for k in range(6)] + [ebd.revcomp(loop[9:11])]
        for step_idx, di in enumerate(steps_rna):
            d_i = dinuc_idx[di]
            row[off_r + 10 + d_i] += 1.0 / 7.0
            row[off_r + 10 + 16 + step_idx * 16 + d_i] = 1.0

        p6, p7 = loop[5], loop[6]
        m6, m7 = float(p6 == partner_p6p7[0]), float(p7 == partner_p6p7[1])
        m67 = float(m6 > 0 and m7 > 0)
        wc_bonds = float(
            (3 if (p6 == partner_p6p7[0] and p6 in ("G", "C")) else (2 if p6 == partner_p6p7[0] else 0)) +
            (3 if (p7 == partner_p6p7[1] and p7 in ("G", "C")) else (2 if p7 == partner_p6p7[1] else 0))
        ) / 6.0
        for idx_h, v in enumerate([m6, m7, m67, wc_bonds, float(p6 in ("A", "G")), float(p7 in ("A", "G"))]):
            row[off_h + idx_h] = v
        if (p6 + p7) in p6p7_idx:
            row[off_h + 6 + p6p7_idx[p6 + p7]] = 1.0

        for g, pos in enumerate(ebd.PROG_POS):
            db, lb = dna[pos], loop[pos]
            if db == lb:
                continue
            if pos <= 6:
                r_base, d_base = lb, ebd.COMP[db]
            else:
                r_base, d_base = ebd.COMP[lb], db
            pair_code = f"r{r_base}:d{d_base}"
            p_i = ebd.MM_PAIR_TO_IDX[pair_code]
            row[off_m + p_i] += 1.0
            row[off_m + 12 + g * 12 + p_i] = 1.0
            j31 = 10 + pos
            f5, f3 = dna31[j31 - 1], dna31[j31 + 1]
            gc5, gc3 = float(f5 in ("G", "C")), float(f3 in ("G", "C"))
            row[mm_flank_offset + 0] += gc5
            row[mm_flank_offset + 1] += gc3
            row[mm_flank_offset + 2] += float(gc5 > 0 and gc3 > 0)
            row[mm_flank_offset + 3] += float(gc5 == 0 and gc3 == 0)
            row[mm_flank_offset + 4] += ebd.calc_dnadna_dg(dna31[j31 - 1 : j31 + 2])
            if pos in (6, 9):
                row[mm_flank_offset + 5] += 1.0
            if pos in (0, 10):
                row[mm_flank_offset + 6] += 1.0
            if pair_code == "rG:dT":
                row[mm_flank_offset + 7] += 1.0
            if pair_code == "rT:dG":
                row[mm_flank_offset + 8] += 1.0

    X_aug, _ = bd2.augment_v02_matrix(X_base, feat_names)
    return X_aug


def summarize_binary(arr: list[dict], keys: list[tuple[str, callable]], n_out_of_filter_pos: int = 0) -> dict:
    y = np.array([c["is_pos"] for c in arr], dtype=np.int32)
    out = {
        "n_pool": int(len(y)),
        "n_pos_in_pool": int(np.sum(y)),
        "n_pos_out_of_filter": int(n_out_of_filter_pos),
        "n_pos_total_empirical": int(np.sum(y) + n_out_of_filter_pos),
    }
    if n_out_of_filter_pos > 0:
        y_tot = np.concatenate([y, np.ones(n_out_of_filter_pos, dtype=np.int32)])
    else:
        y_tot = y
    for k, fn in keys:
        sc = np.array([fn(c) for c in arr], dtype=np.float64)
        order = np.argsort(-sc)
        entry = {
            "auprc": float(average_precision_score(y, sc)),
            "auroc": float(roc_auc_score(y, sc)),
            "top20_hits": int(np.sum(y[order[:20]])),
            "top50_hits": int(np.sum(y[order[:50]])),
        }
        if n_out_of_filter_pos > 0:
            sc_tot = np.concatenate([sc, np.full(n_out_of_filter_pos, -1e9, dtype=np.float64)])
            entry["total_recall_adjusted_auprc"] = float(average_precision_score(y_tot, sc_tot))
        else:
            entry["total_recall_adjusted_auprc"] = entry["auprc"]
        out[k] = entry
    return out


def eval_ecoli_genome(
    t_hero: bd2.HeroV02Scorer,
    d_hero: bd2.HeroV02Scorer,
    t_m0: bd2.HeroV02Scorer,
    d_m0: bd2.HeroV02Scorer,
    feat_names: list[str],
    blocks: dict,
) -> dict:
    t0 = time.time()
    fa = (RAW_THIS / "NZ_CP053602.1.fa").read_text().splitlines()
    gseq = "".join(l.strip() for l in fa if not l.startswith(">")).upper()
    gn = len(gseq)

    # Outcome-blind CT-core 31-mer genomic enumeration storing both s11 and s14
    ct_sites = []
    idx = gseq.find("CT", 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = gseq[idx - 17 : idx + 14]
        if "N" not in s31:
            ct_sites.append((gseq[idx - 7 : idx + 4], gseq[idx - 7 : idx + 7], s31, "+", idx))
        idx = gseq.find("CT", idx + 1)
    idx = gseq.find("AG", 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = rc(gseq[idx - 12 : idx + 19])
        if "N" not in s31:
            ct_sites.append((rc(gseq[idx - 2 : idx + 9]), rc(gseq[idx - 5 : idx + 9]), s31, "-", idx))
        idx = gseq.find("AG", idx + 1)
    print(f"[ecoli] Enumerated {len(ct_sites)} CT-core genomic sites in {time.time()-t0:.1f}s")

    i_dg_open = feat_names.index("fold_dg_open_both")
    prog_rows = list(csv.DictReader(open(PROC_CLD / "target_genomic_prog.tsv"), delimiter="\t"))
    by_construct: dict[str, list[dict]] = {}
    for r in prog_rows:
        by_construct.setdefault(r["Bridge RNA ID"], []).append(r)

    dbl_wt11 = "ACAGTATCTTG"
    dbl_wt14 = "ACAGTATCTTGTAT"

    tbl_pool_all: list[dict] = []
    dbl_pool_all: list[dict] = []
    per_construct_res = []
    n_tbl_out_of_filter = 0
    n_dbl_out_of_filter = 0

    t_records_needed: dict[tuple[str, str, str, str], None] = {}
    d_records_needed: dict[tuple[str, str, str, str], None] = {}
    all_construct_data = {}

    for cid, emp_rows in sorted(by_construct.items()):
        tbl11 = emp_rows[0]["TBL Target 11bp"]
        tbl14 = emp_rows[0]["TBL Target 14bp"]
        assert all(x["TBL Target 11bp"] == tbl11 and x["TBL Target 14bp"] == tbl14 for x in emp_rows)
        brna_t = bd2.make_canonical_brna177(tbl11, dbl_wt11)
        brna_d = brna_t

        emp_lookup = {(r["Insertion Strand"], int(r["Insertion Core Start"])): r for r in emp_rows}
        tbl_cands = []
        dbl_cands = []
        seen_tbl_keys = set()
        seen_dbl_keys = set()

        for s11, s14, s31, st, cor in ct_sites:
            # Strict outcome-blind on-target sequence exclusion: exact 14bp TBL match
            if s14 == tbl14:
                continue
            h_tbl = sum(s11[k] != tbl11[k] for k in range(11))
            h_dbl = sum(s11[k] != dbl_wt11[k] for k in range(11))
            er = emp_lookup.get((st, cor))
            is_emp_ot = (er is not None) and (er["Off-target Category"] != "On-Target")
            reads = 0.5 * (float(er["Bio. Rep. 1 Read Count"]) + float(er["Bio. Rep. 2 Read Count"])) if is_emp_ot else 0.0
            pct = float(er["Avg. Insertion Reads (%)"]) if is_emp_ot else 0.0

            if h_tbl <= 4:
                seen_tbl_keys.add((st, cor))
                tbl_cands.append({
                    "s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor,
                    "h_tbl": h_tbl, "lev11_tbl": levenshtein(s11, tbl11), "lev14_tbl": levenshtein(s14, tbl14),
                    "is_pos": 1 if is_emp_ot else 0, "reads": reads, "pct": pct,
                })
                t_records_needed[(s11, tbl11, brna_t, s31)] = None

            if h_dbl <= 4:
                seen_dbl_keys.add((st, cor))
                # For DBL channel: outcome is empirical insertion associated with donor-arm matching
                dbl_cands.append({
                    "s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor,
                    "h_dbl": h_dbl, "lev11_dbl": levenshtein(s11, dbl_wt11), "lev14_dbl": levenshtein(s14, dbl_wt14),
                    "is_pos": 1 if is_emp_ot else 0, "reads": reads, "pct": pct,
                })
                d_records_needed[(s11, dbl_wt11, brna_d, s31)] = None

        # Count empirical non-OnTarget positives outside each strict sequence filter (never injected into pool!)
        emp_ot_rows = [er for er in emp_rows if er["Off-target Category"] != "On-Target"]
        miss_tbl = sum(1 for er in emp_ot_rows if (er["Insertion Strand"], int(er["Insertion Core Start"])) not in seen_tbl_keys)
        miss_dbl = sum(1 for er in emp_ot_rows if (er["Insertion Strand"], int(er["Insertion Core Start"])) not in seen_dbl_keys)
        n_tbl_out_of_filter += miss_tbl
        n_dbl_out_of_filter += miss_dbl
        all_construct_data[cid] = (tbl11, tbl14, brna_t, brna_d, tbl_cands, dbl_cands, miss_tbl, miss_dbl)

    t_list = list(t_records_needed.keys())
    Xt = compute_v02_features_parallel(t_list, "target", feat_names, blocks)
    mu_t, eta_t = t_hero.predict_batch(Xt)
    _, eta_t_m0 = t_m0.predict_batch(Xt)
    t_scores = {}
    for i, rec in enumerate(t_list):
        s11, tbl11, _, _ = rec
        _, _, _, dgp = fbl.calc_crisproff_dg_components(s11, tbl11, float(Xt[i, i_dg_open]))
        t_scores[rec] = (float(mu_t[i]), float(eta_t[i]), float(eta_t_m0[i]), -float(dgp))

    d_list = list(d_records_needed.keys())
    Xd = compute_v02_features_parallel(d_list, "donor", feat_names, blocks)
    mu_d, eta_d = d_hero.predict_batch(Xd)
    _, eta_d_m0 = d_m0.predict_batch(Xd)
    d_scores = {}
    for i, rec in enumerate(d_list):
        s11, dbl11, _, _ = rec
        _, _, _, dgp = fbl.calc_crisproff_dg_components(s11, dbl11, float(Xd[i, i_dg_open]))
        d_scores[rec] = (float(mu_d[i]), float(eta_d[i]), float(eta_d_m0[i]), -float(dgp))

    for cid, (tbl11, tbl14, brna_t, brna_d, tbl_cands, dbl_cands, miss_tbl, miss_dbl) in sorted(all_construct_data.items()):
        for c in tbl_cands:
            mt, et, em0, m_dgp = t_scores[(c["s11"], tbl11, brna_t, c["s31"])]
            c["eta_tbl"] = et
            c["eta_m0_tbl"] = em0
            c["crisproff_neg_dg"] = m_dgp
        for c in dbl_cands:
            md, ed, em0d, m_dgp_d = d_scores[(c["s11"], dbl_wt11, brna_d, c["s31"])]
            c["eta_dbl"] = ed
            c["eta_m0_dbl"] = em0d
            c["crisproff_neg_dg_dbl"] = m_dgp_d

        yt = np.array([c["is_pos"] for c in tbl_cands], dtype=np.int32)
        ap_tbl = float(average_precision_score(yt, [c["eta_tbl"] for c in tbl_cands])) if np.sum(yt) >= 2 else None
        ap_11 = float(average_precision_score(yt, [-c["lev11_tbl"] for c in tbl_cands])) if np.sum(yt) >= 2 else None
        per_construct_res.append({
            "construct": cid,
            "n_tbl_pool": len(tbl_cands), "n_tbl_pos": int(np.sum(yt)), "n_tbl_missed_out_of_filter": miss_tbl,
            "n_dbl_pool": len(dbl_cands), "n_dbl_pos": sum(c["is_pos"] for c in dbl_cands), "n_dbl_missed_out_of_filter": miss_dbl,
            "tbl_auprc_biophys": ap_tbl, "tbl_auprc_be11mer": ap_11,
        })
        tbl_pool_all.extend(tbl_cands)
        dbl_pool_all.extend(dbl_cands)

    prog_tbl_summary = summarize_binary(
        tbl_pool_all,
        [
            ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
            ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
            ("Neg_Hamming_11mer", lambda c: -c["h_tbl"]),
            ("CRISPRoff_Unfitted_NegDGphys", lambda c: c["crisproff_neg_dg"]),
            ("M0_B54_Base_TBL", lambda c: c["eta_m0_tbl"]),
            ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
        ],
        n_out_of_filter_pos=n_tbl_out_of_filter,
    )

    # Note: for DBL channel evaluation, `is_pos` includes any empirical off-target inside CT & h_dbl <= 4
    # (note: we also report non-on-target DBL summary cleanly; all empirical off-targets in CT & h_dbl<=4 have h_tbl > 4 unless dual-similar)
    prog_dbl_summary = summarize_binary(
        dbl_pool_all,
        [
            ("BridgeEvaluator_11mer_NegLev_DBL", lambda c: -c["lev11_dbl"]),
            ("Full14mer_NegLev_DBL", lambda c: -c["lev14_dbl"]),
            ("Neg_Hamming_11mer_DBL", lambda c: -c["h_dbl"]),
            ("CRISPRoff_Unfitted_NegDGphys_DBL", lambda c: c["crisproff_neg_dg_dbl"]),
            ("M0_B54_Base_DBL", lambda c: c["eta_m0_dbl"]),
            ("BiophysSIM_v02_DBL", lambda c: c["eta_dbl"]),
        ],
        n_out_of_filter_pos=n_dbl_out_of_filter,
    )

    tbl_pos = [c for c in tbl_pool_all if c["is_pos"] == 1]
    quant_tbl = {
        "n_pos_in_tbl_pool": len(tbl_pos),
        "spearman_be_11mer_neg_lev": float(spearmanr([c["pct"] for c in tbl_pos], [-c["lev11_tbl"] for c in tbl_pos]).statistic),
        "spearman_crisproff_neg_dg": float(spearmanr([c["pct"] for c in tbl_pos], [c["crisproff_neg_dg"] for c in tbl_pos]).statistic),
        "spearman_m0_b54_tbl": float(spearmanr([c["pct"] for c in tbl_pos], [c["eta_m0_tbl"] for c in tbl_pos]).statistic),
        "spearman_biophys_tbl": float(spearmanr([c["pct"] for c in tbl_pos], [c["eta_tbl"] for c in tbl_pos]).statistic),
    }

    # Wild-Type IS621 (strictly outcome-blind CT & h_tbl <= 4)
    wt_rows = list(csv.DictReader(open(PROC_CLD / "target_genomic_wt.tsv"), delimiter="\t"))
    wt_tbl11 = wt_rows[0]["TBL Target 11bp"]
    wt_tbl14 = wt_rows[0]["TBL Target 14bp"]
    wt_brna = bd2.make_canonical_brna177(wt_tbl11, dbl_wt11)
    wt_emp = {(r["Insertion Strand"], int(r["Insertion Core Start"])): r for r in wt_rows}
    wt_cands, wt_recs = [], []
    seen_wt = set()
    for s11, s14, s31, st, cor in ct_sites:
        h_tbl = sum(s11[k] != wt_tbl11[k] for k in range(11))
        if h_tbl <= 4:
            seen_wt.add((st, cor))
            er = wt_emp.get((st, cor))
            wt_cands.append({
                "s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor,
                "h_tbl": h_tbl, "lev11_tbl": levenshtein(s11, wt_tbl11), "lev14_tbl": levenshtein(s14, wt_tbl14),
                "is_pos": 1 if er is not None else 0,
                "pct": float(er["Avg. Insertion Reads (%)"]) if er is not None else 0.0,
            })
            wt_recs.append((s11, wt_tbl11, wt_brna, s31))
    n_wt_miss = sum(1 for r in wt_rows if (r["Insertion Strand"], int(r["Insertion Core Start"])) not in seen_wt)
    X_wt = compute_v02_features_parallel(wt_recs, "target", feat_names, blocks)
    _, eta_wt_bio = t_hero.predict_batch(X_wt)
    _, eta_wt_m0 = t_m0.predict_batch(X_wt)
    for i, c in enumerate(wt_cands):
        c["eta_tbl"] = float(eta_wt_bio[i])
        c["eta_m0_tbl"] = float(eta_wt_m0[i])
        _, _, _, dgp = fbl.calc_crisproff_dg_components(c["s11"], wt_tbl11, float(X_wt[i, i_dg_open]))
        c["crisproff_neg_dg"] = -float(dgp)
    wt_summary = summarize_binary(
        wt_cands,
        [
            ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
            ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
            ("CRISPRoff_Unfitted_NegDGphys", lambda c: c["crisproff_neg_dg"]),
            ("M0_B54_Base_TBL", lambda c: c["eta_m0_tbl"]),
            ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
        ],
        n_out_of_filter_pos=n_wt_miss,
    )
    wt_pos = [c for c in wt_cands if c["is_pos"] == 1]
    wt_summary["pos_spearman_be_11mer_neg_lev"] = float(spearmanr([c["pct"] for c in wt_pos], [-c["lev11_tbl"] for c in wt_pos]).statistic)
    wt_summary["pos_spearman_crisproff_neg_dg"] = float(spearmanr([c["pct"] for c in wt_pos], [c["crisproff_neg_dg"] for c in wt_pos]).statistic)
    wt_summary["pos_spearman_m0"] = float(spearmanr([c["pct"] for c in wt_pos], [c["eta_m0_tbl"] for c in wt_pos]).statistic)
    wt_summary["pos_spearman_biophys"] = float(spearmanr([c["pct"] for c in wt_pos], [c["eta_tbl"] for c in wt_pos]).statistic)

    return {
        "candidate_pool_policy": "Strictly outcome-blind CT-core sequence predicates only (`CT & h_tbl <= 4` for TBL channel; `CT & h_dbl <= 4` for DBL channel); zero empirical-row injection (`or er is not None` removed). Total-recall-adjusted AUPRC penalizes out-of-filter empirical positives with score=-1e9.",
        "decomposed_channel_1_programmed_tbl": prog_tbl_summary,
        "decomposed_channel_2_programmed_dbl_halfmatch": prog_dbl_summary,
        "wt_is621_outcome_blind_tbl": wt_summary,
        "per_construct_summary": per_construct_res,
        "quantitative_read_pct_spearman_tbl_pool": quant_tbl,
    }


def read_xlsx_sheet_map(path: pathlib.Path) -> dict[str, list[list[str]]]:
    with zipfile.ZipFile(path) as z:
        sst = []
        ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
        rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{ns}si"):
                sst.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        out = {}
        for sh in wb.findall(f".//{ns}sheet"):
            name = sh.attrib["name"]
            tgt = "xl/" + rmap[sh.attrib[f"{rns}id"]].lstrip("/")
            if tgt.startswith("xl/xl/"):
                tgt = tgt[3:]
            sroot = ET.fromstring(z.read(tgt))
            rows = []
            for row in sroot.findall(f".//{ns}row"):
                vals = []
                for c in row.findall(f"{ns}c"):
                    t = c.attrib.get("t", "")
                    v = c.find(f"{ns}v")
                    txt = v.text if v is not None else ""
                    if t == "s" and txt.isdigit():
                        txt = sst[int(txt)]
                    elif t == "inlineStr":
                        txt = "".join(x.text or "" for x in c.iter(f"{ns}t"))
                    vals.append(txt)
                rows.append(vals)
            out[name] = rows
        return out


def eval_human_enis621(t_hero: bd2.HeroV02Scorer, d_hero: bd2.HeroV02Scorer, t_m0: bd2.HeroV02Scorer, d_m0: bd2.HeroV02Scorer, feat_names: list[str], blocks: dict) -> dict:
    guo = RAW_THIS / "guo2026"
    m6_rows = list(read_xlsx_sheet_map(guo / "MOESM6.xlsx").values())[0]
    m11 = read_xlsx_sheet_map(guo / "MOESM11.xlsx")
    m5 = read_xlsx_sheet_map(guo / "MOESM5.xlsx")

    loci_info = {}
    cur_site = ""
    for r in m6_rows[3:]:
        if len(r) < 5:
            continue
        if r[0].strip():
            cur_site = " ".join(r[0].replace("\xa0", " ").split())
        tgt14, dnr14, kind, brna_seq = r[1].strip(), r[2].strip(), r[3].strip(), r[4].strip()
        if kind in ("bRNA", "ebRNA"):
            assert len(brna_seq) == 177
            loci_info[(cur_site, kind)] = (tgt14, dnr14, brna_seq)

    def parse_fig2(sheet_name: str):
        rows = m11[sheet_name]
        groups = [
            ("IS621-bRNA", "bRNA", "target", 1, 4),
            ("IS621-ebRNA", "ebRNA", "donor", 4, 7),
            ("enIS621-bRNA", "bRNA", "target", 7, 10),
            ("enIS621-ebRNA", "ebRNA", "donor", 10, 13),
            ("enIS621-tbRNA", "bRNA", "target", 13, 16),
            ("enIS621-tebRNA", "ebRNA", "donor", 16, 19),
        ]
        res = []
        for gname, kind, mode, c0, c1 in groups:
            ys, recs = [], []
            for r in rows[3:]:
                if not r or not r[0].strip():
                    continue
                site = " ".join(r[0].replace("\xa0", " ").split())
                if (site, kind) not in loci_info:
                    continue
                vals = [float(r[ci]) for ci in range(c0, min(c1, len(r))) if r[ci].strip()]
                if not vals:
                    continue
                tgt14, dnr14, brna177 = loci_info[(site, kind)]
                seq11 = tgt14[:11] if mode == "target" else dnr14[:11]
                flank5 = "TAATACCACC" if mode == "target" else "GCAGGCCATA"
                flank3 = "AGATGAGCTC" if mode == "target" else "TATTATCCCT"
                dna31 = flank5 + seq11 + flank3
                recs.append((seq11, seq11, brna177, dna31))
                ys.append(float(np.mean(vals)))
            if len(recs) >= 4:
                X = compute_v02_features_parallel(recs, mode, feat_names, blocks)
                hero = t_hero if mode == "target" else d_hero
                m0_mod = t_m0 if mode == "target" else d_m0
                mu, _ = hero.predict_batch(X)
                mu_m0, _ = m0_mod.predict_batch(X)
                res.append({
                    "sheet": sheet_name, "condition": gname, "mode": mode, "n_loci": len(recs),
                    "spearman_vs_pct": float(spearmanr(ys, mu).statistic),
                    "spearman_m0_b54": float(spearmanr(ys, mu_m0).statistic),
                    "scaffold_proxy_note": "177-nt bRNA/ebRNA proxy for 280-nt tbRNA/tebRNA" if "t" in gname else "exact 177-nt",
                })
        return res

    human_efficiency = parse_fig2("Fig. 2d") + parse_fig2("Fig. 2f")

    oxa_tgt14, _, oxa_brna = loci_info[("OXA1L site1", "bRNA")]
    _, oxa_dnr14, oxa_ebrna = loci_info[("OXA1L site1", "ebRNA")]
    oxa_tgt11, oxa_dnr11 = oxa_tgt14[:11], oxa_dnr14[:11]

    def load_gs_sheet(sh_name: str):
        recs = []
        for r in m5[sh_name][2:]:
            if len(r) < 8 or not r[7].strip():
                continue
            off14 = r[7].strip().upper()
            off11 = off14[:11]
            if len(off11) != 11 or any(ch not in "ACGT" for ch in off11):
                continue
            ext3 = (off14[11:] + "AGAGCTC")[:10]
            recs.append((off11, off14, ext3, float(r[3])))
        return recs

    nb_rows = load_gs_sheet("enIS621-no bRNA")
    tb_rows = load_gs_sheet("enIS621-tbRNA")
    te_rows = load_gs_sheet("enIS621-tebRNA")

    t_recs = [("TAATACCACC", r) for r in tb_rows + nb_rows]
    Xt_gs = compute_v02_features_parallel(
        [(r[0], oxa_tgt11, oxa_brna, f5 + r[0] + r[2]) for f5, r in t_recs],
        "target", feat_names, blocks,
    )
    _, eta_tb_all = t_hero.predict_batch(Xt_gs)
    y_tb_bin = [1] * len(tb_rows) + [0] * len(nb_rows)
    tb_auroc = float(roc_auc_score(y_tb_bin, eta_tb_all))
    tb_rho = float(spearmanr([r[3] for r in tb_rows], eta_tb_all[: len(tb_rows)]).statistic)

    d_recs = [("GCAGGCCATA", r) for r in te_rows + nb_rows]
    Xd_gs = compute_v02_features_parallel(
        [(r[0], oxa_dnr11, oxa_ebrna, f5 + r[0] + r[2]) for f5, r in d_recs],
        "donor", feat_names, blocks,
    )
    _, eta_te_all = d_hero.predict_batch(Xd_gs)
    y_te_bin = [1] * len(te_rows) + [0] * len(nb_rows)
    te_auroc = float(roc_auc_score(y_te_bin, eta_te_all))
    te_rho = float(spearmanr([r[3] for r in te_rows], eta_te_all[: len(te_rows)]).statistic)

    y_pool = [1] * (len(tb_rows) + len(te_rows)) + [0] * len(nb_rows)
    eta_nb_pool = 0.5 * (eta_tb_all[len(tb_rows):] + eta_te_all[len(te_rows):])
    eta_pool = np.concatenate([eta_tb_all[: len(tb_rows)], eta_te_all[: len(te_rows)], eta_nb_pool])
    pool_auroc = float(roc_auc_score(y_pool, eta_pool))
    pool_rho = float(spearmanr([r[3] for r in tb_rows + te_rows], eta_pool[: len(tb_rows) + len(te_rows)]).statistic)

    return {
        "folding_scaffold_proxy": "177-nt bRNA/ebRNA proxy for 280-nt tbRNA/tebRNA constructs (trimming internal xrRNA/Csy4 insertions not parameterized by bacterial IS621)",
        "endogenous_human_loci_transfer_boundary_n8": human_efficiency,
        "oxa1l_guideseq_tbrna_target_hero": {
            "n_guided": len(tb_rows), "n_nobrna": len(nb_rows),
            "auroc_vs_nobrna": tb_auroc, "spearman_reads": tb_rho,
        },
        "oxa1l_guideseq_tebrna_donor_hero": {
            "n_guided": len(te_rows), "n_nobrna": len(nb_rows),
            "auroc_vs_nobrna": te_auroc, "spearman_reads": te_rho,
        },
        "oxa1l_guideseq_pooled_matched_channel": {
            "n_guided": len(tb_rows) + len(te_rows), "n_nobrna": len(nb_rows),
            "auroc_vs_nobrna": pool_auroc, "spearman_reads": pool_rho,
        },
    }


def verify_go_python_parity(t_hero: bd2.HeroV02Scorer, d_hero: bd2.HeroV02Scorer, feat_names: list[str]) -> float:
    max_diff = 0.0
    for sc, hero in [("target", t_hero), ("donor", d_hero)]:
        oof_map = {}
        with (WS / "results" / f"{sc}_dev_v02_oof.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                oof_map[r["id"]] = float(r["fullfit_Hero_v02"])
        rows, ids = [], []
        with (PROC_THIS / f"{sc}_dev_biophys.tsv").open() as f:
            rd = csv.reader(f, delimiter="\t")
            next(rd)
            for idx, r in enumerate(rd):
                if idx >= 50:
                    break
                ids.append(r[0])
                rows.append([float(x) for x in r[6:]])
        Xa, _ = bd2.augment_v02_matrix(np.asarray(rows, dtype=np.float64), feat_names)
        mu_py, _ = hero.predict_batch(Xa)
        for rid, py_v in zip(ids, mu_py):
            max_diff = max(max_diff, abs(float(py_v) - oof_map[rid]))
    if max_diff >= 1e-6:
        raise RuntimeError(f"Go-vs-Python v0.2 parity failed: max_diff={max_diff}")
    return max_diff


def main() -> None:
    t0 = time.time()
    hero_bundle = json.loads((WS / "results" / "v02_hero_weights.json").read_text())
    m0_bundle = json.loads((WS / "results" / "v02_m0_weights.json").read_text())
    man = json.loads((PROC_THIS / "feature_blocks.json").read_text())
    feat_names = man["feature_names"]
    blocks = man["blocks"]

    t_hero = bd2.HeroV02Scorer(hero_bundle["target_hero"])
    d_hero = bd2.HeroV02Scorer(hero_bundle["donor_hero"])
    t_m0 = bd2.HeroV02Scorer(m0_bundle["target_m0"])
    d_m0 = bd2.HeroV02Scorer(m0_bundle["donor_m0"])

    max_diff = verify_go_python_parity(t_hero, d_hero, feat_names)
    print(f"[parity] Go-vs-Python full-DEV v0.2 Hero parity OK: max|diff|={max_diff:.2e}")

    ecoli_res = eval_ecoli_genome(t_hero, d_hero, t_m0, d_m0, feat_names, blocks)
    human_res = eval_human_enis621(t_hero, d_hero, t_m0, d_m0, feat_names, blocks)

    out = {
        "go_python_parity_max_diff": max_diff,
        "ecoli_nz_cp053602_validation": ecoli_res,
        "human_enis621_guo2026_validation": human_res,
        "compute_sec": time.time() - t0,
    }
    out_path = WS / "results" / "v03_invivo_validation.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("\n=== E. COLI GENOME-WIDE (NZ_CP053602.1) v0.3 OUTCOME-BLIND DECOMPOSED VALIDATION ===")
    print("Channel 1 (Programmed TBL):", json.dumps(ecoli_res["decomposed_channel_1_programmed_tbl"], indent=2))
    print("Channel 2 (Programmed DBL Half-Match):", json.dumps(ecoli_res["decomposed_channel_2_programmed_dbl_halfmatch"], indent=2))
    print("WT IS621 (TBL):", json.dumps(ecoli_res["wt_is621_outcome_blind_tbl"], indent=2))
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
