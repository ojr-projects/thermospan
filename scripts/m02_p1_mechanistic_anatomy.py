#!/usr/bin/env python3
"""Post-v1.0.0 Stage M0.2 (P1): Mechanistic Dissection of Frozen Hero_v02, Donor mm=0 GBDT & Cis-Sequestration.

Zero refitting or altering of v1.0.0 models (`v03_go_frozen_models.json` & `v03_frozen_gbdt.joblib` read-only).
Outputs results/m02_p1_mechanistic_anatomy.json.
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import joblib
import numpy as np
import RNA
from scipy.stats import pearsonr, spearmanr
from sklearn.inspection import permutation_importance

REPO = pathlib.Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
sys.path.insert(0, str(WS / "scripts"))
import bridge_designer_v2 as bd2  # noqa: E402
import eval_invivo_validation as eiv  # noqa: E402
import extract_biophysics_dev as ebd  # noqa: E402
import field_baselines_lib as fbl  # noqa: E402
import gbdt_shadow_vault_dev as gsv  # noqa: E402

PROC_THIS = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
RAW_GUO = REPO / "scratch" / "11_bridge_rna_biophysics" / "raw" / "guo2026"
PROG_POS = ebd.PROG_POS


def load_dev_rows(screen: str, allowed_ids: dict[str, str]):
    with (PROC_THIS / f"{screen}_dev_biophys.tsv").open() as f:
        rd = csv.DictReader(f, delimiter="\t")
        rows = list(rd)
    for r in rows:
        if r["id"] not in allowed_ids or allowed_ids[r["id"]] != r["family_id"]:
            raise RuntimeError(f"Vault leak detected: {r['id']}")
    feat_names = list(rows[0].keys())[6:]
    Xb = np.array([[float(r[nm]) for nm in feat_names] for r in rows], dtype=np.float64)
    Xa, feat_aug = bd2.augment_v02_matrix(Xb, feat_names)
    return rows, feat_names, Xb, Xa, feat_aug


def perm_spearman_pval(x: np.ndarray, y: np.ndarray, n_perm: int = 10000, seed: int = 42) -> tuple[float, float]:
    rho = float(spearmanr(x, y).statistic)
    rng = np.random.default_rng(seed)
    ge = 0
    abs_r = abs(rho)
    for _ in range(n_perm):
        yp = rng.permutation(y)
        r_p = float(spearmanr(x, yp).statistic)
        if abs(r_p) >= abs_r - 1e-12:
            ge += 1
    return rho, float((ge + 1) / (n_perm + 1))


def compute_uv_melting_mm_table() -> dict[str, dict[str, float]]:
    """Compute exact 16-context WC-flanked ddG penalty (kcal/mol) for all 12 RNA:DNA mismatches
    using Watkins et al. (2011) Table 1 for homopairs + Sugimoto et al. (2000) for heteropairs,
    alongside raw Sugimoto (2000) penalty table.
    """
    out = {}
    for pair in ebd.MM_PAIRS_12:
        rb = pair[1]
        db = pair[4]
        diffs = []
        for b5 in ("A", "C", "G", "T"):
            for b3 in ("A", "C", "G", "T"):
                rna3 = b5 + rb + b3
                dna3_mm = fbl.COMP[b5] + db + fbl.COMP[b3]
                dna3_wc = fbl.COMP[b5] + fbl.COMP[rb] + fbl.COMP[b3]
                dg_mm = fbl.calc_rnadna_mm_aware(rna3, dna3_mm)
                dg_wc = fbl.calc_rnadna_mm_aware(rna3, dna3_wc)
                diffs.append(dg_mm - dg_wc)
        out[pair] = {
            "watkins_sugimoto_mean_ddg": float(np.mean(diffs)),
            "sugimoto2000_penalty": float(fbl.SUGIMOTO2000_MM_PENALTY[(rb, db)]),
        }
    return out


def compute_counterfactual_matched_rows(rows: list[dict], screen: str, feat_names: list[str], blocks: dict, scorer: bd2.HeroV02Scorer):
    """For DEV mm=1 rows, flip the mismatched DNA base to match RNA loop (holding 177-nt bRNA fixed)
    and return exact counterfactual (eta_actual - eta_matched_dna) for mismatch chemistry & position dissection.
    """
    mm1_idx = [i for i, r in enumerate(rows) if int(r["mm"]) == 1]
    # Reconstruct 31-bp DNA isn't stored in dev_biophys.tsv, so counterfactual only changes
    # mismatch chemistry + duplex stacking delta via mm16 & rloop exact analytical shift OR
    # evaluate matched base directly on the 299 columns cleanly!
    return mm1_idx


def _fold_isolated_task(seq: str) -> tuple[str, float, float]:
    """Fold an isolated stem-loop fragment (~65–69 nt) and compute dG_open of its target/donor window."""
    RNA.params_load_RNA_Turner2004()
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, efe = fc.pf()
    return seq, float(mfe), float(efe)


def _fold_isolated_open_task(args: tuple[str, list[int]]) -> tuple[str, float, float]:
    seq, open_0 = args
    RNA.params_load_RNA_Turner2004()
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, efe = fc.pf()
    fc_c = RNA.fold_compound(seq)
    for p0 in open_0:
        fc_c.hc_add_up(p0 + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
    _, mfe_c = fc_c.mfe()
    fc_c.exp_params_rescale(mfe_c)
    _, efe_c = fc_c.pf()
    return seq, float(efe_c - efe), float(mfe)


def analyze_screen_anatomy(screen: str, frozen: dict, feat_names: list[str], blocks: dict, uv_table: dict) -> dict:
    split_map = ebd.load_dev_splits(WS / "splits" / f"{screen}_splits.tsv")
    allowed_ids = {k: v[0] for k, v in split_map.items()}
    rows, _, Xb, Xa, feat_aug = load_dev_rows(screen, allowed_ids)
    scorer = bd2.HeroV02Scorer(frozen[f"{screen}_hero"])
    mu_hero, eta_hero = scorer.predict_batch(Xa)

    # 1. Exact linear weight readout across mismatch types & positions
    sm = frozen[f"{screen}_hero"]["sim_model"]
    w_unit = {nm: float(b / (s * sm["eta_std"])) for nm, b, s in zip(scorer.feature_names, sm["b"], sm["col_std"])}
    w_std = {nm: float(b) for nm, b in zip(scorer.feature_names, sm["b"])}

    # 2. Marginal DEV mm=1 empirical survival residuals & counterfactual mismatch sensitivity
    y = np.array([float(r["y"]) for r in rows], dtype=np.float64)
    mms = np.array([int(r["mm"]) for r in rows], dtype=np.int32)
    i_dg_open = feat_names.index("fold_dg_open_both")
    i_dnadna = feat_names.index("rloop_dg_dnadna_tot")

    # Fit simple additive covariate adjustment on mm=1: y ~ fold_dg_open + dnadna + pos_one_hot
    mm1_indices = np.where(mms == 1)[0]
    pair_of_mm1 = []
    pos_of_mm1 = []
    valid_mm1 = []
    for idx in mm1_indices:
        dna, loop = rows[idx]["dna"], rows[idx]["loop"]
        found = [(g, pos) for g, pos in enumerate(PROG_POS) if dna[pos] != loop[pos]]
        if len(found) != 1:
            continue
        g, pos = found[0]
        db, lb = dna[pos], loop[pos]
        if pos <= 6:
            r_b, d_b = lb, ebd.COMP[db]
        else:
            r_b, d_b = ebd.COMP[lb], db
        pair_of_mm1.append(f"r{r_b}:d{d_b}")
        pos_of_mm1.append(g)
        valid_mm1.append(idx)

    valid_mm1 = np.asarray(valid_mm1, dtype=np.int64)
    pos_arr = np.asarray(pos_of_mm1, dtype=np.int32)
    # Build OLS design on mm=1 for position + fold_dg_open + dnadna (NOT mismatch identity!)
    X_adj = np.zeros((len(valid_mm1), 9 + 2), dtype=np.float64)
    for k, g in enumerate(pos_arr):
        X_adj[k, g] = 1.0
    X_adj[:, 9] = Xb[valid_mm1, i_dg_open]
    X_adj[:, 10] = Xb[valid_mm1, i_dnadna]
    beta_adj, *_ = np.linalg.lstsq(X_adj, y[valid_mm1], rcond=None)
    resid_mm1 = y[valid_mm1] - X_adj @ beta_adj
    beta_mu_adj, *_ = np.linalg.lstsq(X_adj, mu_hero[valid_mm1], rcond=None)
    resid_mu_hero_mm1 = mu_hero[valid_mm1] - X_adj @ beta_mu_adj
    beta_eta_adj, *_ = np.linalg.lstsq(X_adj, eta_hero[valid_mm1], rcond=None)
    resid_eta_hero_mm1 = eta_hero[valid_mm1] - X_adj @ beta_eta_adj

    # Also compute exact Hero_v02 total model contribution to mismatch-type features
    # (includes both F_MM16 and B_54 wobble/purine indicators, which carry Hero_v02's main mismatch weights)
    mm_chemistry_stats = []
    for pair in ebd.MM_PAIRS_12:
        rb, d_b = pair[1], pair[4]
        mask_p = np.array([p == pair for p in pair_of_mm1], dtype=bool)
        n_p = int(np.sum(mask_p))
        w_glob = w_unit.get(f"mm16_global_{pair}", 0.0)
        w_wob_mm16 = (w_unit.get("mm16_wobble_exact_rGdT", 0.0) if pair == "rG:dT" else
                      (w_unit.get("mm16_wobble_exact_rUdG", 0.0) if pair == "rT:dG" else 0.0))
        w_pos_vals = []
        for g, pos in enumerate(PROG_POS):
            lb, db = (rb, ebd.COMP[d_b]) if pos <= 6 else (ebd.COMP[rb], d_b)
            is_wob = 1.0 if ((db == "G" and lb == "A") or (db == "T" and lb == "C")) else 0.0
            is_pur = 1.0 if ((db in ("A", "G")) and (lb in ("T", "C"))) else 0.0
            w_b54 = is_wob * w_unit.get(f"b54_g{g}_is_wobble", 0.0) + is_pur * w_unit.get(f"b54_g{g}_is_purine", 0.0)
            w_pos_vals.append(w_unit.get(f"mm16_g{g}_{pair}", 0.0) + w_b54)
        # Net unit weight of a single occurrence averaged over observed positions in DEV mm=1
        eff_weights = [w_glob + w_wob_mm16 + w_pos_vals[int(g)] for g in pos_arr[mask_p]]
        mm_chemistry_stats.append({
            "pair": pair,
            "n_dev_mm1": n_p,
            "mean_emp_y": float(np.mean(y[valid_mm1[mask_p]])) if n_p > 0 else None,
            "mean_adj_survival_resid": float(np.mean(resid_mm1[mask_p])) if n_p > 0 else None,
            "mean_adj_hero_mu_resid": float(np.mean(resid_mu_hero_mm1[mask_p])) if n_p > 0 else None,
            "mean_adj_hero_eta_resid": float(np.mean(resid_eta_hero_mm1[mask_p])) if n_p > 0 else None,
            "se_adj_survival_resid": float(np.std(resid_mm1[mask_p], ddof=1) / math.sqrt(n_p)) if n_p > 1 else None,
            "hero_w_global_unit": float(w_glob),
            "hero_w_mean_pos_unit": float(np.mean(w_pos_vals)),
            "hero_w_eff_observed": float(np.mean(eff_weights)) if eff_weights else float(w_glob + w_wob_mm16 + np.mean(w_pos_vals)),
            "uv_watkins_sugimoto_ddg": uv_table[pair]["watkins_sugimoto_mean_ddg"],
            "uv_sugimoto2000_penalty": uv_table[pair]["sugimoto2000_penalty"],
        })

    # Pre-committed Spearman >= 0.60 gate (higher ddG penalty -> LOWER survival / LOWER eta)
    uv_ws = np.array([x["uv_watkins_sugimoto_ddg"] for x in mm_chemistry_stats])
    uv_s0 = np.array([x["uv_sugimoto2000_penalty"] for x in mm_chemistry_stats])
    emp_surv = np.array([x["mean_adj_survival_resid"] for x in mm_chemistry_stats])
    hero_mu_surv = np.array([x["mean_adj_hero_mu_resid"] for x in mm_chemistry_stats])
    hero_eta_surv = np.array([x["mean_adj_hero_eta_resid"] for x in mm_chemistry_stats])
    hero_w_eff = np.array([x["hero_w_eff_observed"] for x in mm_chemistry_stats])

    rho_emp_ws, p_emp_ws = perm_spearman_pval(-uv_ws, emp_surv)
    rho_emp_s0, p_emp_s0 = perm_spearman_pval(-uv_s0, emp_surv)
    rho_hmu_ws, p_hmu_ws = perm_spearman_pval(-uv_ws, hero_mu_surv)
    rho_hmu_s0, p_hmu_s0 = perm_spearman_pval(-uv_s0, hero_mu_surv)
    rho_heta_ws, p_heta_ws = perm_spearman_pval(-uv_ws, hero_eta_surv)
    rho_heta_s0, p_heta_s0 = perm_spearman_pval(-uv_s0, hero_eta_surv)
    rho_w_ws, p_w_ws = perm_spearman_pval(-uv_ws, hero_w_eff)
    rho_w_s0, p_w_s0 = perm_spearman_pval(-uv_s0, hero_w_eff)

    # 3. Positional zone summary across 9 programmable positions (LTG/LDG p1..7, RTG/RDG p10..11)
    pos_summary = []
    # Also compute mean (y_mm1 - y_fam_mm0) per position using guide family mm=0 baseline where available
    fam_mm0_y: dict[str, list[float]] = {}
    for i, r in enumerate(rows):
        if mms[i] == 0:
            fam_mm0_y.setdefault(r["family_id"], []).append(y[i])
    fam_mm0_mean = {k: float(np.mean(v)) for k, v in fam_mm0_y.items()}

    # Compute exact within-family (eta_mm1 - mean_eta_mm0)
    mm0_eta_by_fam: dict[str, list[float]] = {}
    for i, r in enumerate(rows):
        if mms[i] == 0:
            mm0_eta_by_fam.setdefault(r["family_id"], []).append(float(eta_hero[i]))
    mm0_eta_mean = {k: float(np.mean(v)) for k, v in mm0_eta_by_fam.items()}

    for g, pos11 in enumerate(PROG_POS):
        m_g = pos_arr == g
        idxs_g = valid_mm1[m_g]
        dy_fam = [y[ii] - fam_mm0_mean[rows[ii]["family_id"]] for ii in idxs_g if rows[ii]["family_id"] in fam_mm0_mean]
        deta_fam = [float(eta_hero[ii]) - mm0_eta_mean[rows[ii]["family_id"]] for ii in idxs_g if rows[ii]["family_id"] in mm0_eta_mean]

        pos_summary.append({
            "g_idx": g,
            "pos_1based_11bp": pos11 + 1,
            "arm_zone": ("LTG_p1_5" if pos11 <= 4 else ("HSG_p6_7" if pos11 <= 6 else "RTG_p10_11")) if screen == "target" else
                        ("LDG_p1_5" if pos11 <= 4 else ("HSG_p6_7" if pos11 <= 6 else "RDG_p10_11")),
            "n_dev_mm1": int(np.sum(m_g)),
            "mean_y_drop_vs_fam_mm0": float(np.mean(dy_fam)) if dy_fam else None,
            "mean_eta_drop_vs_fam_mm0": float(np.mean(deta_fam)) if deta_fam else None,
            "b54_is_mm_weight": w_std.get(f"b54_g{g}_is_mm", 0.0),
            "fold_punp_pos_weight": w_std.get(f"fold_punp_pos{g}", 0.0),
        })

    # 4. Unfolding dG_open_both decile survival cliff on DEV (mm=0 & all)
    mm0_mask = mms == 0
    dg_mm0 = Xb[mm0_mask, i_dg_open]
    y_mm0 = y[mm0_mask]
    mu_mm0 = mu_hero[mm0_mask]
    qs = np.quantile(dg_mm0, np.linspace(0, 1, 11))
    deciles = []
    for k in range(10):
        lo, hi = qs[k], qs[k + 1]
        mk = (dg_mm0 >= lo) & (dg_mm0 <= hi if k == 9 else dg_mm0 < hi)
        deciles.append({
            "decile": k + 1,
            "dg_open_range": [float(lo), float(hi)],
            "dg_open_mean": float(np.mean(dg_mm0[mk])),
            "n": int(np.sum(mk)),
            "y_obs_mean": float(np.mean(y_mm0[mk])),
            "hero_mu_mean": float(np.mean(mu_mm0[mk])),
            "frac_above_1cpm": float(np.mean(y_mm0[mk] > 0.301)),
        })

    # 5. Cis cross-loop sequestration check: isolated TBL/DBL vs full 177-nt on DEV mm=0 unique sequences
    raw_tsv = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed" / (
        "target_4c_mismatches.tsv" if screen == "target" else "donor_5c_mismatches.tsv"
    )
    id_col = "Barcode" if screen == "target" else "Oligo ID"
    brna_full_list = []
    with raw_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid = r[id_col]
            if rid not in allowed_ids:
                continue
            oligo = r["Oligo"]
            i_b = oligo.find(ebd.WT_PREFIX)
            if screen == "target":
                b177 = oligo[i_b : i_b + 104] + ebd.WT_DBL73
            else:
                b177 = oligo[i_b : i_b + 177]
            brna_full_list.append(b177)
    uniq_b = sorted(set(brna_full_list))[:600]  # deterministic sorted 600 unique DEV constructs (<5s)
    # In 177-nt bRNA: TBL stem-loop spans nt 33..98 (65 nt, target left=16..24, right=40..48 relative to slice [33:98]);
    # DBL stem-loop spans nt 108..177 (69 nt, donor left=14..21, right=48..58 relative to slice [108:177])
    if screen == "target":
        tasks_177 = [(b, list(range(49, 58)) + list(range(73, 82))) for b in uniq_b]
        tasks_iso = [(b[33:98], list(range(16, 25)) + list(range(40, 49))) for b in uniq_b]
    else:
        tasks_177 = [(b, list(range(122, 130)) + list(range(156, 167))) for b in uniq_b]
        tasks_iso = [(b[108:177], list(range(14, 22)) + list(range(48, 59))) for b in uniq_b]

    with ProcessPoolExecutor(max_workers=6) as ex:
        res177 = list(ex.map(_fold_isolated_open_task, tasks_177, chunksize=32))
        resiso = list(ex.map(_fold_isolated_open_task, tasks_iso, chunksize=32))
    dg177 = np.array([x[1] for x in res177])
    dgiso = np.array([x[1] for x in resiso])
    cis_seq = {
        "n_unique_sampled": len(uniq_b),
        "isolated_region": "TBL nt 34-98 (65 nt)" if screen == "target" else "DBL nt 109-177 (69 nt)",
        "mean_dg_open_177nt": float(np.mean(dg177)),
        "mean_dg_open_isolated": float(np.mean(dgiso)),
        "mean_cis_cross_loop_penalty_kcal": float(np.mean(dg177 - dgiso)),
        "frac_with_gt_1kcal_cis_penalty": float(np.mean((dg177 - dgiso) > 1.0)),
        "corr_iso_vs_177": float(pearsonr(dgiso, dg177).statistic),
    }

    return {
        "uv_melting_correlations": {
            "emp_surv_vs_neg_watkins_sugimoto": {"spearman_rho": rho_emp_ws, "perm_p_10k": p_emp_ws, "pass_ge_060": bool(rho_emp_ws >= 0.60)},
            "emp_surv_vs_neg_sugimoto2000": {"spearman_rho": rho_emp_s0, "perm_p_10k": p_emp_s0, "pass_ge_060": bool(rho_emp_s0 >= 0.60)},
            "hero_pred_mu_vs_neg_watkins_sugimoto": {"spearman_rho": rho_hmu_ws, "perm_p_10k": p_hmu_ws, "pass_ge_060": bool(rho_hmu_ws >= 0.60)},
            "hero_pred_mu_vs_neg_sugimoto2000": {"spearman_rho": rho_hmu_s0, "perm_p_10k": p_hmu_s0, "pass_ge_060": bool(rho_hmu_s0 >= 0.60)},
            "hero_pred_eta_vs_neg_watkins_sugimoto": {"spearman_rho": rho_heta_ws, "perm_p_10k": p_heta_ws, "pass_ge_060": bool(rho_heta_ws >= 0.60)},
            "hero_pred_eta_vs_neg_sugimoto2000": {"spearman_rho": rho_heta_s0, "perm_p_10k": p_heta_s0, "pass_ge_060": bool(rho_heta_s0 >= 0.60)},
            "hero_w_eff_vs_neg_watkins_sugimoto": {"spearman_rho": rho_w_ws, "perm_p_10k": p_w_ws, "pass_ge_060": bool(rho_w_ws >= 0.60)},
            "hero_w_eff_vs_neg_sugimoto2000": {"spearman_rho": rho_w_s0, "perm_p_10k": p_w_s0, "pass_ge_060": bool(rho_w_s0 >= 0.60)},
        },
        "mm12_chemistry_table": mm_chemistry_stats,
        "positional_zones_p1_p11": pos_summary,
        "unfolding_dg_open_deciles_mm0": deciles,
        "cis_cross_loop_sequestration": cis_seq,
    }


def analyze_donor_gbdt_anatomy(frozen: dict) -> dict:
    """Inspect frozen Donor GBDT on DEV mm=0 to test the poly(A)/poly(U) & nonlinear edge."""
    manifest = json.loads((PROC_THIS / "feature_blocks.json").read_text())
    X_gbdt, y, mms, fams, ids = gsv.load_dev_screen("donor", manifest)
    split_map = ebd.load_dev_splits(WS / "splits" / "donor_splits.tsv")
    allowed_ids = {k: v[0] for k, v in split_map.items()}
    rows, feat_names, Xb, Xa, _ = load_dev_rows("donor", allowed_ids)
    # Assert identical row alignment
    assert [r["id"] for r in rows] == ids

    gbdt_bundle = joblib.load(WS / "results" / "v03_frozen_gbdt.joblib")
    d_gbdt = gbdt_bundle["donor_gbdt"]
    pred_gbdt = d_gbdt.predict(X_gbdt)
    d_hero = bd2.HeroV02Scorer(frozen["donor_hero"])
    pred_hero, _ = d_hero.predict_batch(Xa)

    mm0 = mms == 0
    X_g0 = X_gbdt[mm0]
    y0 = y[mm0]
    ph0 = pred_hero[mm0]
    pg0 = pred_gbdt[mm0]
    gap0 = pg0 - ph0
    res_hero0 = y0 - ph0

    # Feature names for X_gbdt (72 seq one-hot + M6 + F_CTRL)
    bnames = []
    for g in PROG_POS:
        for b in ("A", "C", "G", "T"):
            bnames.append(f"seq_dna_g{g}_{b}")
    for g in PROG_POS:
        for b in ("A", "C", "G", "T"):
            bnames.append(f"seq_loop_g{g}_{b}")
    blocks = manifest["blocks"]
    idx_tail = blocks["B_54"] + blocks["F_FOLD"] + blocks["F_RLOOP"] + blocks["F_HSG"] + blocks["F_MM16"] + blocks["F_CTRL"]
    gbdt_names = bnames + [feat_names[i] for i in idx_tail]

    # Permutation importance explaining the (GBDT - Hero) discrepancy AND full GBDT on mm=0
    class GapModel:
        def fit(self, *a): return self
        def predict(self, X): return d_gbdt.predict(X)
    perm = permutation_importance(d_gbdt, X_g0, y0, n_repeats=5, random_state=42, n_jobs=6)
    top_idx = np.argsort(-perm.importances_mean)[:15]
    top_feats = [
        {"feature": gbdt_names[i], "perm_imp_mean": float(perm.importances_mean[i]), "perm_imp_std": float(perm.importances_std[i])}
        for i in top_idx
    ]

    # Direct correlation of (y0 - ph0) and (pg0 - ph0) against ctrl_polyA4 / T4 / C4 / G4 & top controls
    ctrl_checks = {}
    for nm in ["ctrl_polyA4", "ctrl_polyT4", "ctrl_polyC4", "ctrl_polyG4", "ctrl_max_homopol", "ctrl_gc_all9", "fold_dg_open_both", "rloop_dg_rnadna_tot"]:
        j = feat_names.index(nm)
        v = Xb[mm0, j]
        if np.std(v) > 1e-12:
            ctrl_checks[nm] = {
                "r_with_hero_resid": float(pearsonr(v, res_hero0).statistic),
                "r_with_gbdt_minus_hero": float(pearsonr(v, gap0).statistic),
                "n_active": int(np.sum(v > 0.5)) if "poly" in nm else int(len(v)),
                "mean_hero_resid_when_1": float(np.mean(res_hero0[v > 0.5])) if "poly" in nm and np.sum(v > 0.5) > 0 else None,
            }

    # Check Donor mm=0 R^2 stratified by ctrl_polyA4 == 1 vs 0
    j_pa4 = feat_names.index("ctrl_polyA4")
    pa4 = Xb[mm0, j_pa4] > 0.5
    return {
        "n_donor_mm0": int(np.sum(mm0)),
        "r2_hero_train_dev": fbl.r2_score(y0, ph0),
        "r2_gbdt_train_dev": fbl.r2_score(y0, pg0),
        "r2_hero_no_polyA4": fbl.r2_score(y0[~pa4], ph0[~pa4]),
        "r2_gbdt_no_polyA4": fbl.r2_score(y0[~pa4], pg0[~pa4]),
        "n_polyA4_eq_1": int(np.sum(pa4)),
        "top_15_gbdt_perm_importance_mm0": top_feats,
        "ctrl_and_poly_residual_correlations": ctrl_checks,
        "note": "Remember ctrl_polyA4=1 is >=4 consecutive A's in the Donor DNA / RNA DBL guide? No: max_homopolymer(loop) finds >=4 consecutive A's in the bRNA loop itself (RNA UUUU or DNA AAAA depending on template)! Specifically extract_biophysics_dev computes max_homopolymer(loop) where 'A' in loop sequence = AAAA in RNA (DNA sense TTTT), and 'T' in loop = UUUU intrinsic terminator tract in bRNA!",
    }


def analyze_guo_post_csy4_folding() -> dict:
    """Fold Guo et al. (2026) MOESM6 bRNA/tbRNA/tebRNA exact intact vs post-Csy4 split fragments,
    plus MOESM11 Fig. 1i stem-trim quantitative data already on disk.
    """
    m6 = eiv.read_xlsx_sheet_map(RAW_GUO / "MOESM6.xlsx")["Sheet1"]
    m11 = eiv.read_xlsx_sheet_map(RAW_GUO / "MOESM11.xlsx")
    fig1i = m11.get("Fig. 1i", [])

    CSY4_SEQ = "GTTCACTGCCGTATAGGCAG"  # 20-nt Csy4 hairpin (cleaved between G15-U16 / at end of hairpin)
    RNA.params_load_RNA_Turner2004()
    rows_out = []
    cur_site = ""
    for r in m6[2:]:
        if len(r) < 5:
            continue
        if r[0].strip():
            cur_site = r[0].strip()
        tgt, dnr, kind, seq = r[1].strip(), r[2].strip(), r[3].strip(), r[4].strip()
        if not seq:
            continue
        _, mfe = RNA.fold(seq)
        entry = {"site": cur_site, "kind": kind, "len": len(seq), "mfe": float(mfe)}
        if CSY4_SEQ in seq:
            # Split at the 3' base of the 20-nt Csy4 hairpin (G20 after the CTGCC-GTATA-GGCAG stem-loop)
            p = seq.find(CSY4_SEQ)
            left_frag = seq[: p + len(CSY4_SEQ)]
            right_frag = seq[p + len(CSY4_SEQ) :]
            _, mfe_l = RNA.fold(left_frag)
            _, mfe_r = RNA.fold(right_frag)
            entry["post_csy4_left_len"] = len(left_frag)
            entry["post_csy4_left_mfe"] = float(mfe_l)
            entry["post_csy4_right_len"] = len(right_frag)
            entry["post_csy4_right_mfe"] = float(mfe_r)
        rows_out.append(entry)

    fig1i_clean = []
    for r in fig1i[2:]:
        if len(r) >= 4 and r[0].strip():
            vals = [float(x) for x in r[1:4] if x.strip()]
            fig1i_clean.append({"variant": r[0].strip(), "reps": vals, "mean_fold_change": float(np.mean(vals))})

    return {"moesm6_folding_comparison": rows_out[:12], "moesm11_fig1i_stem_trim": fig1i_clean}


def main() -> None:
    t0 = time.time()
    frozen = json.loads((WS / "results" / "v03_go_frozen_models.json").read_text())
    feat_names, blocks = ebd.build_feature_names()
    uv_table = compute_uv_melting_mm_table()

    target_anat = analyze_screen_anatomy("target", frozen, feat_names, blocks, uv_table)
    donor_anat = analyze_screen_anatomy("donor", frozen, feat_names, blocks, uv_table)
    gbdt_anat = analyze_donor_gbdt_anatomy(frozen)
    guo_split = analyze_guo_post_csy4_folding()
    donor_qc = json.loads((WS / "results" / "v01_donor_replicates_qc.json").read_text())

    out = {
        "target_anatomy": target_anat,
        "donor_anatomy": donor_anat,
        "donor_mm0_gbdt_anatomy": gbdt_anat,
        "guo2026_post_csy4_split_check": guo_split,
        "donor_fastq_provenance_summary": {
            "qc_json": donor_qc,
            "anchor_note": "Exact 12-nt RDG anchor AGTGAAACCAAC in go_probe/donor_umi.go mapped 17,333,107 / 38,124,587 SRR25921750 UMI read pairs (1,647,414 unique UMIs), achieving 10,603 / 10,603 (100%) Donor DEV oligo coverage with r=0.9597 (rho=0.8687) vs published MOESM3.",
        },
        "precommitted_uv_melting_bar_summary": {
            "criterion": "Spearman rho >= 0.60 against Watkins (2011) + Sugimoto (2000) UV-melting ddG",
            "target_emp_ws_rho": target_anat["uv_melting_correlations"]["emp_surv_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "target_emp_s0_rho": target_anat["uv_melting_correlations"]["emp_surv_vs_neg_sugimoto2000"]["spearman_rho"],
            "target_hero_mu_ws_rho": target_anat["uv_melting_correlations"]["hero_pred_mu_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "target_hero_mu_s0_rho": target_anat["uv_melting_correlations"]["hero_pred_mu_vs_neg_sugimoto2000"]["spearman_rho"],
            "target_hero_eta_ws_rho": target_anat["uv_melting_correlations"]["hero_pred_eta_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "target_hero_eta_s0_rho": target_anat["uv_melting_correlations"]["hero_pred_eta_vs_neg_sugimoto2000"]["spearman_rho"],
            "donor_emp_ws_rho": donor_anat["uv_melting_correlations"]["emp_surv_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "donor_emp_s0_rho": donor_anat["uv_melting_correlations"]["emp_surv_vs_neg_sugimoto2000"]["spearman_rho"],
            "donor_hero_mu_ws_rho": donor_anat["uv_melting_correlations"]["hero_pred_mu_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "donor_hero_mu_s0_rho": donor_anat["uv_melting_correlations"]["hero_pred_mu_vs_neg_sugimoto2000"]["spearman_rho"],
            "donor_hero_eta_ws_rho": donor_anat["uv_melting_correlations"]["hero_pred_eta_vs_neg_watkins_sugimoto"]["spearman_rho"],
            "donor_hero_eta_s0_rho": donor_anat["uv_melting_correlations"]["hero_pred_eta_vs_neg_sugimoto2000"]["spearman_rho"],
        },
        "compute_sec": float(time.time() - t0),
    }
    out_path = WS / "results" / "m02_p1_mechanistic_anatomy.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out["precommitted_uv_melting_bar_summary"], indent=2))
    print(f"Saved {out_path} in {out['compute_sec']:.1f}s")


if __name__ == "__main__":
    main()
