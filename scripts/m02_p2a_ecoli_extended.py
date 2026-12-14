#!/usr/bin/env python3
"""Post-v1.0.0 Stage M0.2 (P2a): [T11-D8] 4bp-RTG Fix, Stratified E. coli Metrics, & Zero-Parameter p12-14 Extension.

Strictly preserves immutable v1.0.0 artifacts (`results/v03_invivo_validation.json` untouched).
Outputs results/m02_p2a_ecoli_extended.json.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import time

import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

REPO = pathlib.Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
sys.path.insert(0, str(WS / "scripts"))
import bridge_designer_v2 as bd2  # noqa: E402
import eval_invivo_validation as eiv  # noqa: E402
import extract_biophysics_dev as ebd  # noqa: E402
import field_baselines_lib as fbl  # noqa: E402

RAW_THIS = REPO / "scratch" / "11_bridge_rna_biophysics" / "raw"
PROC_CLD = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
PROC_THIS = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"


def calc_ddg_p12_14(prog14: str, site14: str) -> float:
    """Zero-parameter Sugimoto (1995/2000) / Watkins (2011) - SantaLucia (2004) excess ddG over p11->p14.

    Computes right-arm RNA:DNA minus DNA:DNA duplex stability across the 3 extended steps
    beyond the 11-bp Hero core (p11->p12, p12->p13, p13->p14), cancelling initiation constants.
    """
    assert len(prog14) == 14 and len(site14) == 14
    # Oriented 5'->3' RNA for p8..p14 is revcomp(prog14[7:14]); paired DNA strand is site14[7:14][::-1]
    rna_7 = bd2.rc(prog14[7:14])
    dna_7_rev = site14[7:14][::-1]
    rna_4 = bd2.rc(prog14[7:11])
    dna_4_rev = site14[7:11][::-1]

    # RNA:DNA contribution from extending p8..p11 (4bp RTG/RDG) to p8..p14 (7bp RTG/RDG)
    dg_rnadna_ext = fbl.calc_rnadna_mm_aware(rna_7, dna_7_rev) - fbl.calc_rnadna_mm_aware(rna_4, dna_4_rev)

    # DNA:DNA dsDNA melting cost across the exact 3 internal dimers (10:12, 11:13, 12:14)
    dg_dnadna_ext = 0.0
    for k in (10, 11, 12):
        dim = site14[k : k + 2]
        key = f"{dim}/{fbl.COMP[dim[0]]}{fbl.COMP[dim[1]]}"
        h, s = fbl.DNA_NN4[key]
        dg_dnadna_ext += fbl.dg37(h, s)
    return float(dg_rnadna_ext - dg_dnadna_ext)


def compute_dev_right_arm_slope(frozen_models: dict, screen: str) -> float:
    """Strictly DEV-derived d(eta_hero)/d(ddG_right) slope (zero E. coli fitting)."""
    scorer = bd2.HeroV02Scorer(frozen_models[f"{screen}_hero"])
    with (PROC_THIS / f"{screen}_dev_biophys.tsv").open() as f:
        rd = csv.DictReader(f, delimiter="\t")
        rows = list(rd)
    feat_names = list(rows[0].keys())[6:]
    Xb = np.array([[float(r[nm]) for nm in feat_names] for r in rows], dtype=np.float64)
    Xa, _ = bd2.augment_v02_matrix(Xb, feat_names)
    _, eta = scorer.predict_batch(Xa)
    ddg_r = np.array([
        fbl.calc_rnadna_mm_aware(bd2.rc(r["loop"][7:11]), r["dna"][7:11][::-1]) - fbl.calc_dnadna_dg(r["dna"][7:11])
        for r in rows
    ], dtype=np.float64)
    return float(np.cov(eta, ddg_r, ddof=0)[0, 1] / np.var(ddg_r, ddof=0))


def paired_boot_delta_auprc(
    arr: list[dict],
    fn_a,
    fn_b,
    n_out_of_filter: int = 0,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict:
    """Exact tie-aware vectorized stratified bootstrap CI95 on (AUPRC_a - AUPRC_b)."""
    y = np.array([c["is_pos"] for c in arr], dtype=np.int32)
    sa = np.array([fn_a(c) for c in arr], dtype=np.float64)
    sb = np.array([fn_b(c) for c in arr], dtype=np.float64)

    _, inv_a = np.unique(-sa, return_inverse=True)
    n_va = int(inv_a.max()) + 1
    _, inv_b = np.unique(-sb, return_inverse=True)
    n_vb = int(inv_b.max()) + 1

    def fast_ap(inv: np.ndarray, n_v: int, w_pos: np.ndarray, w_tot: np.ndarray, n_out: int) -> float:
        tp_g = np.bincount(inv, weights=w_pos, minlength=n_v)
        np_g = np.bincount(inv, weights=w_tot, minlength=n_v)
        tot_p = float(np.sum(tp_g)) + float(n_out)
        if tot_p <= 0:
            return 0.0
        tp_c = np.cumsum(tp_g)
        all_c = np.cumsum(np_g)
        nz = tp_g > 0
        return float(np.sum((tp_c[nz] / all_c[nz]) * (tp_g[nz] / tot_p)))

    w_pos0 = y.astype(np.float64)
    w_tot0 = np.ones(len(y), dtype=np.float64)
    pt_a = fast_ap(inv_a, n_va, w_pos0, w_tot0, 0)
    pt_b = fast_ap(inv_b, n_vb, w_pos0, w_tot0, 0)
    assert abs(pt_a - float(average_precision_score(y, sa))) < 1e-12
    assert abs(pt_b - float(average_precision_score(y, sb))) < 1e-12
    pt_pool = pt_a - pt_b
    pt_tot = fast_ap(inv_a, n_va, w_pos0, w_tot0, n_out_of_filter) - fast_ap(inv_b, n_vb, w_pos0, w_tot0, n_out_of_filter)

    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    n_all = len(y)
    rng = np.random.default_rng(seed)
    deltas = np.empty(n_boot, dtype=np.float64)
    deltas_tot = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        pi = rng.choice(pos_idx, size=len(pos_idx), replace=True)
        ni = rng.choice(neg_idx, size=len(neg_idx), replace=True)
        wp = np.bincount(pi, minlength=n_all).astype(np.float64)
        wt = wp + np.bincount(ni, minlength=n_all).astype(np.float64)
        deltas[b] = fast_ap(inv_a, n_va, wp, wt, 0) - fast_ap(inv_b, n_vb, wp, wt, 0)
        deltas_tot[b] = fast_ap(inv_a, n_va, wp, wt, n_out_of_filter) - fast_ap(inv_b, n_vb, wp, wt, n_out_of_filter)
    return {
        "delta_auprc_pool": pt_pool,
        "ci95_pool": [float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))],
        "delta_auprc_tot_adj": pt_tot,
        "ci95_tot_adj": [float(np.percentile(deltas_tot, 2.5)), float(np.percentile(deltas_tot, 97.5))],
    }


def score_dataset(
    all_construct_data: dict,
    cids: list[str],
    t_scores: dict,
    d_scores: dict,
    slope_t: float,
    slope_d: float,
    dbl_wt11: str,
    dbl_wt14: str,
) -> dict:
    tbl_pool, dbl_pool = [], []
    n_tbl_miss, n_dbl_miss = 0, 0
    per_c = []
    n_ontarget_leaked_tbl = 0
    n_ontarget_leaked_dbl = 0

    for cid in sorted(cids):
        tbl11, tbl14, brna_t, brna_d, tbl_cands, dbl_cands, miss_tbl, miss_dbl, n_ot_tbl, n_ot_dbl = all_construct_data[cid]
        n_ontarget_leaked_tbl += n_ot_tbl
        n_ontarget_leaked_dbl += n_ot_dbl
        n_tbl_miss += miss_tbl
        n_dbl_miss += miss_dbl

        t_copy = []
        for c in tbl_cands:
            cc = dict(c)
            _, et, em0, m_dgp = t_scores[(cc["s11"], tbl11, brna_t, cc["s31"])]
            cc["eta_tbl"] = et
            cc["eta_m0_tbl"] = em0
            cc["crisproff_neg_dg"] = m_dgp
            cc["eta_tbl_ext14"] = et + slope_t * calc_ddg_p12_14(tbl14, cc["s14"])
            t_copy.append(cc)

        d_copy = []
        for c in dbl_cands:
            cc = dict(c)
            _, ed, em0d, m_dgp_d = d_scores[(cc["s11"], dbl_wt11, brna_d, cc["s31"])]
            cc["eta_dbl"] = ed
            cc["eta_m0_dbl"] = em0d
            cc["crisproff_neg_dg_dbl"] = m_dgp_d
            # Use Target's p10-11 physical energy scale vs Donor's own scale? Record native Donor scale cleanly.
            cc["eta_dbl_ext14"] = ed + slope_d * calc_ddg_p12_14(dbl_wt14, cc["s14"])
            cc["eta_dbl_ext14_tscale"] = ed + slope_t * calc_ddg_p12_14(dbl_wt14, cc["s14"])
            d_copy.append(cc)

        yt = np.array([c["is_pos"] for c in t_copy], dtype=np.int32)
        yd = np.array([c["is_pos"] for c in d_copy], dtype=np.int32)
        per_c.append({
            "construct": cid,
            "rtg_type": "7bp-RTG" if "7bp" in cid else "4bp-RTG",
            "n_tbl_pool": len(t_copy),
            "n_tbl_pos": int(np.sum(yt)),
            "n_tbl_out_of_filter": miss_tbl,
            "tbl_auprc_be11": float(average_precision_score(yt, [-c["lev11_tbl"] for c in t_copy])) if np.sum(yt) >= 1 else None,
            "tbl_auprc_full14": float(average_precision_score(yt, [-c["lev14_tbl"] for c in t_copy])) if np.sum(yt) >= 1 else None,
            "tbl_auprc_m0": float(average_precision_score(yt, [c["eta_m0_tbl"] for c in t_copy])) if np.sum(yt) >= 1 else None,
            "tbl_auprc_hero11": float(average_precision_score(yt, [c["eta_tbl"] for c in t_copy])) if np.sum(yt) >= 1 else None,
            "tbl_auprc_hero14_ext": float(average_precision_score(yt, [c["eta_tbl_ext14"] for c in t_copy])) if np.sum(yt) >= 1 else None,
            "dbl_auprc_be11": float(average_precision_score(yd, [-c["lev11_dbl"] for c in d_copy])) if np.sum(yd) >= 1 else None,
            "dbl_auprc_full14": float(average_precision_score(yd, [-c["lev14_dbl"] for c in d_copy])) if np.sum(yd) >= 1 else None,
            "dbl_auprc_hero11": float(average_precision_score(yd, [c["eta_dbl"] for c in d_copy])) if np.sum(yd) >= 1 else None,
            "dbl_auprc_hero14_ext": float(average_precision_score(yd, [c["eta_dbl_ext14"] for c in d_copy])) if np.sum(yd) >= 1 else None,
            "dbl_auprc_hero14_tscale": float(average_precision_score(yd, [c["eta_dbl_ext14_tscale"] for c in d_copy])) if np.sum(yd) >= 1 else None,
        })
        tbl_pool.extend(t_copy)
        dbl_pool.extend(d_copy)

    macro_tbl = {}
    for key in ["tbl_auprc_be11", "tbl_auprc_full14", "tbl_auprc_m0", "tbl_auprc_hero11", "tbl_auprc_hero14_ext"]:
        vals = [x[key] for x in per_c if x[key] is not None]
        macro_tbl[key] = float(np.mean(vals)) if vals else None
    macro_dbl = {}
    for key in ["dbl_auprc_be11", "dbl_auprc_full14", "dbl_auprc_hero11", "dbl_auprc_hero14_ext", "dbl_auprc_hero14_tscale"]:
        vals = [x[key] for x in per_c if x[key] is not None]
        macro_dbl[key] = float(np.mean(vals)) if vals else None

    tbl_models = [
        ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
        ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
        ("Neg_Hamming_11mer", lambda c: -c["h_tbl"]),
        ("CRISPRoff_Unfitted_NegDGphys", lambda c: c["crisproff_neg_dg"]),
        ("M0_B54_Base_TBL", lambda c: c["eta_m0_tbl"]),
        ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
        ("BiophysSIM_Ext14bp_TBL", lambda c: c["eta_tbl_ext14"]),
    ]
    dbl_models = [
        ("BridgeEvaluator_11mer_NegLev_DBL", lambda c: -c["lev11_dbl"]),
        ("Full14mer_NegLev_DBL", lambda c: -c["lev14_dbl"]),
        ("Neg_Hamming_11mer_DBL", lambda c: -c["h_dbl"]),
        ("M0_B54_Base_DBL", lambda c: c["eta_m0_dbl"]),
        ("BiophysSIM_v02_DBL", lambda c: c["eta_dbl"]),
        ("BiophysSIM_Ext14bp_DBL", lambda c: c["eta_dbl_ext14"]),
        ("BiophysSIM_Ext14bp_TScale_DBL", lambda c: c["eta_dbl_ext14_tscale"]),
    ]
    return {
        "n_constructs": len(cids),
        "n_ontarget_leaked_tbl": n_ontarget_leaked_tbl,
        "n_ontarget_leaked_dbl": n_ontarget_leaked_dbl,
        "tbl_pooled": eiv.summarize_binary(tbl_pool, tbl_models, n_out_of_filter_pos=n_tbl_miss),
        "dbl_pooled": eiv.summarize_binary(dbl_pool, dbl_models, n_out_of_filter_pos=n_dbl_miss),
        "tbl_macro_per_construct": macro_tbl,
        "dbl_macro_per_construct": macro_dbl,
        "paired_boot_tbl_ext14_vs_hero11": paired_boot_delta_auprc(
            tbl_pool, lambda c: c["eta_tbl_ext14"], lambda c: c["eta_tbl"], n_out_of_filter=n_tbl_miss
        ),
        "paired_boot_tbl_ext14_vs_full14": paired_boot_delta_auprc(
            tbl_pool, lambda c: c["eta_tbl_ext14"], lambda c: -c["lev14_tbl"], n_out_of_filter=n_tbl_miss
        ),
        "paired_boot_tbl_hero11_vs_be11": paired_boot_delta_auprc(
            tbl_pool, lambda c: c["eta_tbl"], lambda c: -c["lev11_tbl"], n_out_of_filter=n_tbl_miss
        ),
        "paired_boot_dbl_ext14_vs_hero11": paired_boot_delta_auprc(
            dbl_pool, lambda c: c["eta_dbl_ext14"], lambda c: c["eta_dbl"], n_out_of_filter=n_dbl_miss
        ),
        "paired_boot_dbl_ext14_vs_full14": paired_boot_delta_auprc(
            dbl_pool, lambda c: c["eta_dbl_ext14"], lambda c: -c["lev14_dbl"], n_out_of_filter=n_dbl_miss
        ),
        "per_construct": per_c,
    }


def main() -> None:
    t0 = time.time()
    frozen = json.loads((WS / "results" / "v03_go_frozen_models.json").read_text())
    t_hero = bd2.HeroV02Scorer(frozen["target_hero"])
    d_hero = bd2.HeroV02Scorer(frozen["donor_hero"])
    t_m0 = bd2.HeroV02Scorer(frozen["target_m0"])
    d_m0 = bd2.HeroV02Scorer(frozen["donor_m0"])
    feat_names, blocks = ebd.build_feature_names()

    slope_t = compute_dev_right_arm_slope(frozen, "target")
    slope_d = compute_dev_right_arm_slope(frozen, "donor")
    print(f"[P2a] DEV-frozen right-arm slopes: target={slope_t:+.6f}, donor={slope_d:+.6f} per kcal/mol")

    fa = (RAW_THIS / "NZ_CP053602.1.fa").read_text().splitlines()
    gseq = "".join(l.strip() for l in fa if not l.startswith(">")).upper()
    gn = len(gseq)
    ct_sites = []
    idx = gseq.find("CT", 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = gseq[idx - 17 : idx + 14]
        if "N" not in s31:
            ct_sites.append((gseq[idx - 7 : idx + 4], gseq[idx - 7 : idx + 7], s31, "+", idx))
        idx = gseq.find("CT", idx + 1)
    idx = gseq.find("AG", 20)
    while idx != -1 and idx + 20 <= gn:
        s31 = bd2.rc(gseq[idx - 12 : idx + 19])
        if "N" not in s31:
            ct_sites.append((bd2.rc(gseq[idx - 2 : idx + 9]), bd2.rc(gseq[idx - 5 : idx + 9]), s31, "-", idx))
        idx = gseq.find("AG", idx + 1)

    prog_rows = list(csv.DictReader(open(PROC_CLD / "target_genomic_prog.tsv"), delimiter="\t"))
    by_construct: dict[str, list[dict]] = {}
    for r in prog_rows:
        by_construct.setdefault(r["Bridge RNA ID"], []).append(r)

    dbl_wt11 = "ACAGTATCTTG"
    dbl_wt14 = "ACAGTATCTTGTAT"

    def build_constructs(fix_4bp_bug: bool):
        data = {}
        t_rec = {}
        d_rec = {}
        for cid, emp_rows in sorted(by_construct.items()):
            tbl11 = emp_rows[0]["TBL Target 11bp"]
            tbl14 = emp_rows[0]["TBL Target 14bp"]
            is_7bp = "7bp" in cid
            brna_t = bd2.make_canonical_brna177(tbl11, dbl_wt11)
            brna_d = brna_t
            emp_lookup = {(r["Insertion Strand"], int(r["Insertion Core Start"])): r for r in emp_rows}
            tbl_cands, dbl_cands = [], []
            seen_tbl, seen_dbl = set(), set()
            n_ot_tbl, n_ot_dbl = 0, 0
            for s11, s14, s31, st, cor in ct_sites:
                if fix_4bp_bug:
                    if (is_7bp and s14 == tbl14) or ((not is_7bp) and s11 == tbl11):
                        continue
                else:
                    if s14 == tbl14:
                        continue
                h_tbl = sum(s11[k] != tbl11[k] for k in range(11))
                h_dbl = sum(s11[k] != dbl_wt11[k] for k in range(11))
                er = emp_lookup.get((st, cor))
                is_ontarg_row = (er is not None) and (er["Off-target Category"] == "On-Target")
                is_emp_ot = (er is not None) and (not is_ontarg_row)
                reads = 0.5 * (float(er["Bio. Rep. 1 Read Count"]) + float(er["Bio. Rep. 2 Read Count"])) if is_emp_ot else 0.0
                pct = float(er["Avg. Insertion Reads (%)"]) if is_emp_ot else 0.0

                if h_tbl <= 4:
                    if is_ontarg_row:
                        n_ot_tbl += 1
                    seen_tbl.add((st, cor))
                    tbl_cands.append({
                        "s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor,
                        "h_tbl": h_tbl, "lev11_tbl": fbl.levenshtein(s11, tbl11), "lev14_tbl": fbl.levenshtein(s14, tbl14),
                        "is_pos": 1 if is_emp_ot else 0, "reads": reads, "pct": pct,
                    })
                    t_rec[(s11, tbl11, brna_t, s31)] = None
                if h_dbl <= 4:
                    if is_ontarg_row:
                        n_ot_dbl += 1
                    seen_dbl.add((st, cor))
                    dbl_cands.append({
                        "s11": s11, "s14": s14, "s31": s31, "strand": st, "core_start": cor,
                        "h_dbl": h_dbl, "lev11_dbl": fbl.levenshtein(s11, dbl_wt11), "lev14_dbl": fbl.levenshtein(s14, dbl_wt14),
                        "is_pos": 1 if is_emp_ot else 0, "reads": reads, "pct": pct,
                    })
                    d_rec[(s11, dbl_wt11, brna_d, s31)] = None
            emp_ot_rows = [er for er in emp_rows if er["Off-target Category"] != "On-Target"]
            miss_tbl = sum(1 for er in emp_ot_rows if (er["Insertion Strand"], int(er["Insertion Core Start"])) not in seen_tbl)
            miss_dbl = sum(1 for er in emp_ot_rows if (er["Insertion Strand"], int(er["Insertion Core Start"])) not in seen_dbl)
            data[cid] = (tbl11, tbl14, brna_t, brna_d, tbl_cands, dbl_cands, miss_tbl, miss_dbl, n_ot_tbl, n_ot_dbl)
        return data, t_rec, d_rec

    data_buggy, t_rec_b, d_rec_b = build_constructs(fix_4bp_bug=False)
    data_fixed, t_rec_f, d_rec_f = build_constructs(fix_4bp_bug=True)
    all_t_list = sorted(set(t_rec_b.keys()) | set(t_rec_f.keys()))
    all_d_list = sorted(set(d_rec_b.keys()) | set(d_rec_f.keys()))

    i_dg_open = feat_names.index("fold_dg_open_both")
    Xt = eiv.compute_v02_features_parallel(all_t_list, "target", feat_names, blocks)
    mu_t, eta_t = t_hero.predict_batch(Xt)
    _, eta_t_m0 = t_m0.predict_batch(Xt)
    t_scores = {}
    for i, rec in enumerate(all_t_list):
        _, _, _, dgp = fbl.calc_crisproff_dg_components(rec[0], rec[1], float(Xt[i, i_dg_open]))
        t_scores[rec] = (float(mu_t[i]), float(eta_t[i]), float(eta_t_m0[i]), -float(dgp))

    Xd = eiv.compute_v02_features_parallel(all_d_list, "donor", feat_names, blocks)
    mu_d, eta_d = d_hero.predict_batch(Xd)
    _, eta_d_m0 = d_m0.predict_batch(Xd)
    d_scores = {}
    for i, rec in enumerate(all_d_list):
        _, _, _, dgp = fbl.calc_crisproff_dg_components(rec[0], rec[1], float(Xd[i, i_dg_open]))
        d_scores[rec] = (float(mu_d[i]), float(eta_d[i]), float(eta_d_m0[i]), -float(dgp))

    all_cids = sorted(by_construct.keys())
    cids_4bp = [c for c in all_cids if "4bp" in c]
    cids_7bp = [c for c in all_cids if "7bp" in c]

    res_buggy_all = score_dataset(data_buggy, all_cids, t_scores, d_scores, slope_t, slope_d, dbl_wt11, dbl_wt14)
    res_fixed_all = score_dataset(data_fixed, all_cids, t_scores, d_scores, slope_t, slope_d, dbl_wt11, dbl_wt14)
    res_fixed_4bp = score_dataset(data_fixed, cids_4bp, t_scores, d_scores, slope_t, slope_d, dbl_wt11, dbl_wt14)
    res_fixed_7bp = score_dataset(data_fixed, cids_7bp, t_scores, d_scores, slope_t, slope_d, dbl_wt11, dbl_wt14)
    assert res_fixed_all["n_ontarget_leaked_tbl"] == 0, "Leaked On-Target row after [T11-D8] fix!"

    # WT IS621 (with zero-parameter p12-14 extension guard)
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
                "h_tbl": h_tbl, "lev11_tbl": fbl.levenshtein(s11, wt_tbl11), "lev14_tbl": fbl.levenshtein(s14, wt_tbl14),
                "is_pos": 1 if er is not None else 0,
            })
            wt_recs.append((s11, wt_tbl11, wt_brna, s31))
    n_wt_miss = sum(1 for r in wt_rows if (r["Insertion Strand"], int(r["Insertion Core Start"])) not in seen_wt)
    X_wt = eiv.compute_v02_features_parallel(wt_recs, "target", feat_names, blocks)
    _, eta_wt_bio = t_hero.predict_batch(X_wt)
    for i, c in enumerate(wt_cands):
        c["eta_tbl"] = float(eta_wt_bio[i])
        c["eta_tbl_ext14"] = c["eta_tbl"] + slope_t * calc_ddg_p12_14(wt_tbl14, c["s14"])
    wt_res = eiv.summarize_binary(
        wt_cands,
        [
            ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
            ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
            ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
            ("BiophysSIM_Ext14bp_TBL", lambda c: c["eta_tbl_ext14"]),
        ],
        n_out_of_filter_pos=n_wt_miss,
    )

    # Check pre-committed P2a stop bar
    ap_7bp_hero11 = res_fixed_7bp["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"]
    ap_7bp_ext14 = res_fixed_7bp["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"]
    ap_7bp_full14 = res_fixed_7bp["tbl_pooled"]["Full14mer_NegLev"]["auprc"]
    ap_dbl_hero11 = res_fixed_all["dbl_pooled"]["BiophysSIM_v02_DBL"]["auprc"]
    ap_dbl_ext14 = res_fixed_all["dbl_pooled"]["BiophysSIM_Ext14bp_DBL"]["auprc"]
    ap_dbl_tscale = res_fixed_all["dbl_pooled"]["BiophysSIM_Ext14bp_TScale_DBL"]["auprc"]
    ap_dbl_full14 = res_fixed_all["dbl_pooled"]["Full14mer_NegLev_DBL"]["auprc"]
    ap_wt_ext14 = wt_res["BiophysSIM_Ext14bp_TBL"]["auprc"]

    stop_bar_pass = bool(
        (ap_7bp_ext14 > ap_7bp_hero11)
        and (ap_dbl_ext14 > ap_dbl_hero11)
        and (ap_wt_ext14 >= 0.80)
    )

    out = {
        "dev_right_arm_slopes": {"target_eta_per_kcal": slope_t, "donor_eta_per_kcal": slope_d},
        "t11_d8_bug_comparison": {
            "v03_buggy_all8": {
                "n_ontarget_leaked_tbl": res_buggy_all["n_ontarget_leaked_tbl"],
                "tbl_pooled": res_buggy_all["tbl_pooled"],
                "tbl_macro_per_construct": res_buggy_all["tbl_macro_per_construct"],
            },
            "p2a_fixed_all8": {
                "n_ontarget_leaked_tbl": res_fixed_all["n_ontarget_leaked_tbl"],
                "tbl_pooled": res_fixed_all["tbl_pooled"],
                "tbl_macro_per_construct": res_fixed_all["tbl_macro_per_construct"],
            },
        },
        "p2a_fixed_all8": res_fixed_all,
        "p2a_fixed_4bp_rtg": res_fixed_4bp,
        "p2a_fixed_7bp_rtg": res_fixed_7bp,
        "wt_is621": wt_res,
        "stop_bar_verdict": {
            "7bp_tbl_ext14_gt_hero11": bool(ap_7bp_ext14 > ap_7bp_hero11),
            "7bp_tbl_hero11_vs_ext14_vs_full14": [ap_7bp_hero11, ap_7bp_ext14, ap_7bp_full14],
            "dbl_ext14_gt_hero11": bool(ap_dbl_ext14 > ap_dbl_hero11),
            "dbl_hero11_vs_ext14_vs_tscale_vs_full14": [ap_dbl_hero11, ap_dbl_ext14, ap_dbl_tscale, ap_dbl_full14],
            "wt_ext14_ge_080": bool(ap_wt_ext14 >= 0.80),
            "wt_ext14_auprc": ap_wt_ext14,
            "adopt_extended_14bp": stop_bar_pass,
        },
        "patel2026_supplement_check": (
            "NO_PRECALLED_TABLE: Patel et al. (bioRxiv 10.64898/2026.04.29.721476) deposited raw Nanopore "
            "reads (PRJNA1522500) and plasmid/design tables (Supplementary Table 1); bioRxiv supplement URL "
            "is Cloudflare-gated and BridgeEvaluator repo provides no >=20-site multi-phyla off-target table. "
            "Zero raw FASTQs downloaded per P2b stop bar."
        ),
        "compute_sec": float(time.time() - t0),
    }
    out_path = WS / "results" / "m02_p2a_ecoli_extended.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out["stop_bar_verdict"], indent=2))
    print(f"Saved {out_path} in {out['compute_sec']:.1f}s")


if __name__ == "__main__":
    main()
