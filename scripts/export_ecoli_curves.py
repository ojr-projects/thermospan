#!/usr/bin/env python3
"""Export exact E. coli PR and ROC curves for Main Fig. 5 (Stage M2b visual upgrade).

Reads strictly from frozen/committed models & read-only raw/processed caches,
verifies < 1e-10 parity against results/m02_p2a_ecoli_extended.json and
results/v03_invivo_validation.json, and writes results/m02b_ecoli_curves.json.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import time

import numpy as np
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

WS = pathlib.Path(__file__).resolve().parent.parent
MULTICOLLIS = WS.parent / "Multicollis-maximalis"
sys.path.insert(0, str(WS / "scripts"))

import bridge_designer_v2 as bd2  # noqa: E402
import eval_invivo_validation as eiv  # noqa: E402
import extract_biophysics_dev as ebd  # noqa: E402
import field_baselines_lib as fbl  # noqa: E402

RAW_THIS = MULTICOLLIS / "scratch" / "11_bridge_rna_biophysics" / "raw"
PROC_CLD = MULTICOLLIS / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
PROC_THIS = MULTICOLLIS / "scratch" / "11_bridge_rna_biophysics" / "processed"


def calc_ddg_p12_14(prog14: str, site14: str) -> float:
    """Zero-parameter Sugimoto (1995/2000) / Watkins (2011) - SantaLucia (2004) excess ddG over p11->p14."""
    assert len(prog14) == 14 and len(site14) == 14
    rna_7 = bd2.rc(prog14[7:14])
    dna_7_rev = site14[7:14][::-1]
    rna_4 = bd2.rc(prog14[7:11])
    dna_4_rev = site14[7:11][::-1]
    dg_rnadna_ext = fbl.calc_rnadna_mm_aware(rna_7, dna_7_rev) - fbl.calc_rnadna_mm_aware(rna_4, dna_4_rev)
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
        rows = list(csv.DictReader(f, delimiter="\t"))
    feat_names = list(rows[0].keys())[6:]
    Xb = np.array([[float(r[nm]) for nm in feat_names] for r in rows], dtype=np.float64)
    Xa, _ = bd2.augment_v02_matrix(Xb, feat_names)
    _, eta = scorer.predict_batch(Xa)
    ddg_r = np.array([
        fbl.calc_rnadna_mm_aware(bd2.rc(r["loop"][7:11]), r["dna"][7:11][::-1]) - fbl.calc_dnadna_dg(r["dna"][7:11])
        for r in rows
    ], dtype=np.float64)
    return float(np.cov(eta, ddg_r, ddof=0)[0, 1] / np.var(ddg_r, ddof=0))


def compact_pr_roc(y: np.ndarray, sc: np.ndarray) -> dict:
    """Compute exact PR (ascending recall, where='pre') and ROC curves with verified area parity."""
    ap_exact = float(average_precision_score(y, sc))
    auroc_exact = float(roc_auc_score(y, sc))

    prec_desc, rec_desc, _ = precision_recall_curve(y, sc)
    # Reverse into ascending recall (0.0 -> 1.0) so AP = sum(diff(rec_asc) * prec_asc[1:])
    rec_asc = rec_desc[::-1]
    prec_asc = prec_desc[::-1]
    ap_check = float(np.sum(np.diff(rec_asc) * prec_asc[1:]))
    assert abs(ap_check - ap_exact) < 1e-10, f"PR reverse parity failed: {ap_check} vs {ap_exact}"

    # Keep every recall-step endpoint (i and i+1 where rec_asc changes) + ~60 evenly spaced anchors
    keep_pr = {0, len(rec_asc) - 1}
    jump_idx = np.where(np.diff(rec_asc) > 0)[0]
    for i in jump_idx:
        keep_pr.add(int(i))
        keep_pr.add(int(i + 1))
    for i in np.linspace(0, len(rec_asc) - 1, 80, dtype=int):
        keep_pr.add(int(i))
    idx_pr = sorted(keep_pr)
    rec_ds = rec_asc[idx_pr]
    prec_ds = prec_asc[idx_pr]
    ap_ds = float(np.sum(np.diff(rec_ds) * prec_ds[1:]))
    assert abs(ap_ds - ap_exact) < 1e-10, f"Downsampled PR parity failed: {ap_ds} vs {ap_exact}"

    fpr, tpr, _ = roc_curve(y, sc)
    keep_roc = {0, len(fpr) - 1}
    roc_jump = np.where(np.diff(tpr) > 0)[0]
    for i in roc_jump:
        keep_roc.add(int(i))
        keep_roc.add(int(i + 1))
    for i in np.linspace(0, len(fpr) - 1, 100, dtype=int):
        keep_roc.add(int(i))
    idx_roc = sorted(keep_roc)
    fpr_ds = fpr[idx_roc]
    tpr_ds = tpr[idx_roc]
    roc_ds = float(np.trapezoid(tpr_ds, fpr_ds))
    assert abs(roc_ds - auroc_exact) < 1e-4, f"Downsampled ROC parity failed: {roc_ds} vs {auroc_exact}"

    return {
        "auprc": ap_exact,
        "auroc": auroc_exact,
        "recall": [round(float(v), 6) for v in rec_ds],
        "precision": [round(float(v), 6) for v in prec_ds],
        "fpr": [round(float(v), 6) for v in fpr_ds],
        "tpr": [round(float(v), 6) for v in tpr_ds],
    }


def main() -> None:
    t0 = time.time()
    frozen = json.loads((WS / "results" / "v03_go_frozen_models.json").read_text())
    p2a_ref = json.loads((WS / "results" / "m02_p2a_ecoli_extended.json").read_text())
    v03_ref = json.loads((WS / "results" / "v03_invivo_validation.json").read_text())

    t_hero = bd2.HeroV02Scorer(frozen["target_hero"])
    d_hero = bd2.HeroV02Scorer(frozen["donor_hero"])
    t_m0 = bd2.HeroV02Scorer(frozen["target_m0"])
    d_m0 = bd2.HeroV02Scorer(frozen["donor_m0"])
    feat_names, blocks = ebd.build_feature_names()

    slope_t = compute_dev_right_arm_slope(frozen, "target")
    slope_d = compute_dev_right_arm_slope(frozen, "donor")
    assert abs(slope_t - p2a_ref["dev_right_arm_slopes"]["target_eta_per_kcal"]) < 1e-10
    assert abs(slope_d - p2a_ref["dev_right_arm_slopes"]["donor_eta_per_kcal"]) < 1e-10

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

    data = {}
    t_rec, d_rec = {}, {}
    for cid, emp_rows in sorted(by_construct.items()):
        tbl11 = emp_rows[0]["TBL Target 11bp"]
        tbl14 = emp_rows[0]["TBL Target 14bp"]
        is_7bp = "7bp" in cid
        brna_t = bd2.make_canonical_brna177(tbl11, dbl_wt11)
        brna_d = brna_t
        emp_lookup = {(r["Insertion Strand"], int(r["Insertion Core Start"])): r for r in emp_rows}
        tbl_cands, dbl_cands = [], []
        n_ot_tbl = 0
        for s11, s14, s31, st, cor in ct_sites:
            # Post-fix on-target exclusion predicate
            if (is_7bp and s14 == tbl14) or ((not is_7bp) and s11 == tbl11):
                continue
            h_tbl = sum(s11[k] != tbl11[k] for k in range(11))
            h_dbl = sum(s11[k] != dbl_wt11[k] for k in range(11))
            er = emp_lookup.get((st, cor))
            is_ontarg_row = (er is not None) and (er["Off-target Category"] == "On-Target")
            is_emp_ot = (er is not None) and (not is_ontarg_row)
            if h_tbl <= 4:
                if is_ontarg_row:
                    n_ot_tbl += 1
                tbl_cands.append({
                    "s11": s11, "s14": s14, "s31": s31,
                    "lev11_tbl": fbl.levenshtein(s11, tbl11),
                    "lev14_tbl": fbl.levenshtein(s14, tbl14),
                    "is_pos": 1 if is_emp_ot else 0,
                })
                t_rec[(s11, tbl11, brna_t, s31)] = None
            if h_dbl <= 4:
                dbl_cands.append({
                    "s11": s11, "s14": s14, "s31": s31,
                    "lev11_dbl": fbl.levenshtein(s11, dbl_wt11),
                    "lev14_dbl": fbl.levenshtein(s14, dbl_wt14),
                    "is_pos": 1 if is_emp_ot else 0,
                })
                d_rec[(s11, dbl_wt11, brna_d, s31)] = None
        assert n_ot_tbl == 0
        data[cid] = (tbl11, tbl14, brna_t, brna_d, tbl_cands, dbl_cands)

    all_t_list = sorted(t_rec.keys())
    all_d_list = sorted(d_rec.keys())
    i_dg_open = feat_names.index("fold_dg_open_both")

    Xt = eiv.compute_v02_features_parallel(all_t_list, "target", feat_names, blocks)
    _, eta_t = t_hero.predict_batch(Xt)
    _, eta_t_m0 = t_m0.predict_batch(Xt)
    t_scores = {
        rec: (float(eta_t[i]), float(eta_t_m0[i]))
        for i, rec in enumerate(all_t_list)
    }

    Xd = eiv.compute_v02_features_parallel(all_d_list, "donor", feat_names, blocks)
    _, eta_d = d_hero.predict_batch(Xd)
    _, eta_d_m0 = d_m0.predict_batch(Xd)
    d_scores = {
        rec: (float(eta_d[i]), float(eta_d_m0[i]))
        for i, rec in enumerate(all_d_list)
    }

    def collect_pool(cids: list[str]):
        tp, dp = [], []
        for cid in sorted(cids):
            tbl11, tbl14, brna_t, brna_d, tc, dc = data[cid]
            for c in tc:
                cc = dict(c)
                et, em0 = t_scores[(cc["s11"], tbl11, brna_t, cc["s31"])]
                cc["eta_tbl"] = et
                cc["eta_m0_tbl"] = em0
                cc["eta_tbl_ext14"] = et + slope_t * calc_ddg_p12_14(tbl14, cc["s14"])
                tp.append(cc)
            for c in dc:
                cc = dict(c)
                ed, em0d = d_scores[(cc["s11"], dbl_wt11, brna_d, cc["s31"])]
                cc["eta_dbl"] = ed
                cc["eta_m0_dbl"] = em0d
                ddg14 = calc_ddg_p12_14(dbl_wt14, cc["s14"])
                cc["eta_dbl_ext14"] = ed + slope_d * ddg14
                cc["eta_dbl_ext14_tscale"] = ed + slope_t * ddg14
                dp.append(cc)
        return tp, dp

    all_cids = sorted(by_construct.keys())
    cids_4bp = [c for c in all_cids if "4bp" in c]
    cids_7bp = [c for c in all_cids if "7bp" in c]

    tp_all, dp_all = collect_pool(all_cids)
    tp_4bp, _ = collect_pool(cids_4bp)
    tp_7bp, _ = collect_pool(cids_7bp)

    def build_curves_and_verify(pool: list[dict], specs: list[tuple[str, callable]], ref_dict: dict) -> dict:
        y = np.array([c["is_pos"] for c in pool], dtype=np.int32)
        out = {"n_pool": int(len(y)), "n_pos": int(np.sum(y)), "models": {}}
        for name, fn in specs:
            sc = np.array([fn(c) for c in pool], dtype=np.float64)
            res = compact_pr_roc(y, sc)
            assert abs(res["auprc"] - ref_dict[name]["auprc"]) < 1e-10, f"AUPRC mismatch {name}: {res['auprc']} vs {ref_dict[name]['auprc']}"
            assert abs(res["auroc"] - ref_dict[name]["auroc"]) < 1e-10, f"AUROC mismatch {name}: {res['auroc']} vs {ref_dict[name]['auroc']}"
            out["models"][name] = res
        return out

    tbl_specs = [
        ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
        ("BiophysSIM_Ext14bp_TBL", lambda c: c["eta_tbl_ext14"]),
        ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
        ("M0_B54_Base_TBL", lambda c: c["eta_m0_tbl"]),
        ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
    ]
    dbl_specs = [
        ("BiophysSIM_Ext14bp_TScale_DBL", lambda c: c["eta_dbl_ext14_tscale"]),
        ("Full14mer_NegLev_DBL", lambda c: -c["lev14_dbl"]),
        ("BiophysSIM_Ext14bp_DBL", lambda c: c["eta_dbl_ext14"]),
        ("M0_B54_Base_DBL", lambda c: c["eta_m0_dbl"]),
        ("BridgeEvaluator_11mer_NegLev_DBL", lambda c: -c["lev11_dbl"]),
        ("BiophysSIM_v02_DBL", lambda c: c["eta_dbl"]),
    ]

    prog_4bp_tbl = build_curves_and_verify(tp_4bp, tbl_specs, p2a_ref["p2a_fixed_4bp_rtg"]["tbl_pooled"])
    prog_7bp_tbl = build_curves_and_verify(tp_7bp, tbl_specs, p2a_ref["p2a_fixed_7bp_rtg"]["tbl_pooled"])
    prog_all8_tbl = build_curves_and_verify(tp_all, tbl_specs, p2a_ref["p2a_fixed_all8"]["tbl_pooled"])
    prog_all8_dbl = build_curves_and_verify(dp_all, dbl_specs, p2a_ref["p2a_fixed_all8"]["dbl_pooled"])

    # WT IS621 (including M0 and CRISPRoff from v03_invivo_validation.json)
    wt_rows = list(csv.DictReader(open(PROC_CLD / "target_genomic_wt.tsv"), delimiter="\t"))
    wt_tbl11 = wt_rows[0]["TBL Target 11bp"]
    wt_tbl14 = wt_rows[0]["TBL Target 14bp"]
    wt_brna = bd2.make_canonical_brna177(wt_tbl11, dbl_wt11)
    wt_emp = {(r["Insertion Strand"], int(r["Insertion Core Start"])): r for r in wt_rows}
    wt_cands, wt_recs = [], []
    for s11, s14, s31, st, cor in ct_sites:
        h_tbl = sum(s11[k] != wt_tbl11[k] for k in range(11))
        if h_tbl <= 4:
            er = wt_emp.get((st, cor))
            wt_cands.append({
                "s11": s11, "s14": s14, "s31": s31,
                "lev11_tbl": fbl.levenshtein(s11, wt_tbl11),
                "lev14_tbl": fbl.levenshtein(s14, wt_tbl14),
                "is_pos": 1 if er is not None else 0,
            })
            wt_recs.append((s11, wt_tbl11, wt_brna, s31))

    X_wt = eiv.compute_v02_features_parallel(wt_recs, "target", feat_names, blocks)
    _, eta_wt_bio = t_hero.predict_batch(X_wt)
    _, eta_wt_m0 = t_m0.predict_batch(X_wt)
    for i, c in enumerate(wt_cands):
        _, _, _, dgp = fbl.calc_crisproff_dg_components(c["s11"], wt_tbl11, float(X_wt[i, i_dg_open]))
        c["eta_tbl"] = float(eta_wt_bio[i])
        c["eta_m0_tbl"] = float(eta_wt_m0[i])
        c["crisproff_neg_dg"] = -float(dgp)
        c["eta_tbl_ext14"] = c["eta_tbl"] + slope_t * calc_ddg_p12_14(wt_tbl14, c["s14"])

    wt_v03_ref = v03_ref["ecoli_nz_cp053602_validation"]["wt_is621_outcome_blind_tbl"]
    wt_ref_merged = dict(p2a_ref["wt_is621"])
    wt_ref_merged["M0_B54_Base_TBL"] = wt_v03_ref["M0_B54_Base_TBL"]
    wt_ref_merged["CRISPRoff_Unfitted_NegDGphys"] = wt_v03_ref["CRISPRoff_Unfitted_NegDGphys"]

    wt_specs = [
        ("BiophysSIM_v02_TBL", lambda c: c["eta_tbl"]),
        ("BiophysSIM_Ext14bp_TBL", lambda c: c["eta_tbl_ext14"]),
        ("BridgeEvaluator_11mer_NegLev", lambda c: -c["lev11_tbl"]),
        ("M0_B54_Base_TBL", lambda c: c["eta_m0_tbl"]),
        ("CRISPRoff_Unfitted_NegDGphys", lambda c: c["crisproff_neg_dg"]),
        ("Full14mer_NegLev", lambda c: -c["lev14_tbl"]),
    ]
    wt_is621 = build_curves_and_verify(wt_cands, wt_specs, wt_ref_merged)

    out = {
        "wt_is621": wt_is621,
        "prog_4bp_tbl": prog_4bp_tbl,
        "prog_7bp_tbl": prog_7bp_tbl,
        "prog_all8_tbl": prog_all8_tbl,
        "prog_all8_dbl": prog_all8_dbl,
        "compute_sec": round(float(time.time() - t0), 2),
    }
    out_path = WS / "results" / "m02b_ecoli_curves.json"
    out_path.write_text(json.dumps(out, separators=(",", ":")))
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['compute_sec']:.1f}s")


if __name__ == "__main__":
    main()
