#!/usr/bin/env python3
"""DEV-only Evaluation of Missing Field Baselines (`AUDIT 1B` [T11-D1], [T11-D2a], [T11-D4b]):
  1. BridgeEvaluator v1.0.0 (`Patel et al., bioRxiv May 2026`):
       RNA.fold MFE + RNAforester structural similarity `[0, 1]` against native IS621
  2. CRISPRoff-adapted physical free-energy baseline (`Alkan et al. 2018` / `Watkins 2011` / `Sugimoto 2000`):
       dG_phys = dG_RNA:DNA(mm-aware) - dG_DNA:DNA + dG_open(ViennaRNA)
       - Unfitted zero-shot Spearman rho
       - 3-term linear Ridge & 3-term spline SIM across 10-fold family-disjoint DEV CV
  3. Practical wet-lab top-1 / top-3 & top-10% / top-20% linear CPM enrichment & dead-guide rejection (`mm=0`)

Strict Line-1 Vault Guard: VAL_DEV and VAULT_FINAL remain 100% sealed.
"""

from __future__ import annotations

import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge

sys.path.insert(0, str(Path(__file__).resolve().parent))
import field_baselines_lib as fbl

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
RAW_PROC = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
PROC = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
RNAFORESTER_BIN = "/home/oliver/micromamba/envs/chimera/bin/RNAforester"

WT_PREFIX = "AGTGCAGAGAAAATCGGCCAG"
WT_DBL73 = "CCCAAAGTGATAAACCGGACAGTATCATGGACCGGTTTTCCCGGTAATCCGTATTTGCAAGGTTGGTTTCACT"


def assert_vault_locked() -> None:
    if not (WS / "splits" / ".vault_locked").exists():
        raise RuntimeError("Missing splits/.vault_locked")


def _worker_rnaforester(seq: str) -> tuple[str, float, float]:
    return fbl.bridge_evaluator_score_brna(seq, RNAFORESTER_BIN)


def fit_1d_cubic_spline_predict(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray, n_knots: int = 7, l2: float = 1.0) -> np.ndarray:
    qs = np.linspace(0.05, 0.95, n_knots)
    knots = np.quantile(x_tr, qs)

    def basis(x: np.ndarray) -> np.ndarray:
        cols = [np.ones_like(x), x]
        for k in knots:
            cols.append(np.maximum(0.0, x - k) ** 3)
        return np.column_stack(cols)

    B_tr = basis(x_tr)
    B_te = basis(x_te)
    pen = np.eye(B_tr.shape[1]) * l2
    pen[0, 0] = 0.0
    w = np.linalg.solve(B_tr.T @ B_tr + pen, B_tr.T @ y_tr)
    return B_te @ w


def eval_screen_baselines(screen: str, manifest: dict) -> dict:
    t0 = time.time()
    split_path = WS / "splits" / f"{screen}_splits.tsv"
    allowed: dict[str, str] = {}
    with split_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["split"] != "DEV":
                continue  # Strict Line-1 Vault Guard
            allowed[r["id"]] = r["family_id"]

    # Load exact 177-nt bRNAs from raw processed file strictly filtered by DEV IDs
    raw_path = RAW_PROC / ("target_4c_mismatches.tsv" if screen == "target" else "donor_5c_mismatches.tsv")
    id_col = "Barcode" if screen == "target" else "Oligo ID"
    brna_by_id: dict[str, str] = {}
    with raw_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid = r[id_col]
            if rid not in allowed:
                continue  # Strict Line-1 Vault Guard
            oligo = r["Oligo"]
            i_brna = oligo.find(WT_PREFIX)
            assert i_brna >= 0
            if screen == "target":
                brna_177 = oligo[i_brna : i_brna + 104] + WT_DBL73
            else:
                brna_177 = oligo[i_brna : i_brna + 177]
            assert len(brna_177) == 177
            brna_by_id[rid] = brna_177

    # Load DEV biophysical matrix + OOF predictions from Hero v0.2 & M0
    oof_path = WS / "results" / f"{screen}_dev_v02_oof.tsv"
    oof_map: dict[str, tuple[float, float]] = {}
    with oof_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["id"] not in allowed:
                raise RuntimeError(f"Vault leak in {oof_path}: {r['id']}")
            oof_map[r["id"]] = (float(r["oof_M0"]), float(r["oof_Hero_v02"]))

    name_to_idx = {nm: i for i, nm in enumerate(manifest["feature_names"])}
    i_dg_open = name_to_idx["fold_dg_open_both"]
    b54_idxs = manifest["blocks"]["B_54"]

    ids, fams, mms, ys = [], [], [], []
    m0_oof, hero_oof = [], []
    dg_rna_arr, dg_dna_arr, dg_open_arr, dg_phys_arr = [], [], [], []
    X_b54 = []
    uniq_brna: dict[str, None] = {}

    tsv_path = PROC / f"{screen}_dev_biophys.tsv"
    with tsv_path.open() as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        assert len(hdr) == 6 + manifest["n_features"]
        for row in rd:
            rid, fam, dna, loop, mm_s, y_s = row[:6]
            if rid not in allowed or allowed[rid] != fam:
                raise RuntimeError(f"Vault leak in {tsv_path}: {rid}")
            feats = [float(v) for v in row[6:]]
            dg_open = feats[i_dg_open]
            dgr, dgd, dgo, dgp = fbl.calc_crisproff_dg_components(dna, loop, dg_open)
            ids.append(rid)
            fams.append(fam)
            mms.append(int(mm_s))
            ys.append(float(y_s))
            pm0, ph = oof_map[rid]
            m0_oof.append(pm0)
            hero_oof.append(ph)
            dg_rna_arr.append(dgr)
            dg_dna_arr.append(dgd)
            dg_open_arr.append(dgo)
            dg_phys_arr.append(dgp)
            X_b54.append([feats[j] for j in b54_idxs])
            uniq_brna[brna_by_id[rid]] = None

    # Compute exact RNAforester scores across unique 177-nt bRNAs in parallel
    t_rf = time.time()
    rf_cache: dict[str, tuple[float, float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, mfe, sim in ex.map(_worker_rnaforester, list(uniq_brna.keys()), chunksize=32):
            rf_cache[seq] = (mfe, sim)
    print(f"[{screen}] RNAforester computed for {len(rf_cache)} unique bRNAs in {time.time()-t_rf:.1f}s")

    be_mfe = np.array([rf_cache[brna_by_id[rid]][0] for rid in ids], dtype=np.float64)
    be_sim = np.array([rf_cache[brna_by_id[rid]][1] for rid in ids], dtype=np.float64)
    y = np.asarray(ys, dtype=np.float64)
    mm = np.asarray(mms, dtype=np.int32)
    p_m0 = np.asarray(m0_oof, dtype=np.float64)
    p_hero = np.asarray(hero_oof, dtype=np.float64)
    Xb54 = np.asarray(X_b54, dtype=np.float64)

    dg_rna = np.asarray(dg_rna_arr, dtype=np.float64)
    dg_dna = np.asarray(dg_dna_arr, dtype=np.float64)
    dg_open = np.asarray(dg_open_arr, dtype=np.float64)
    dg_phys = np.asarray(dg_phys_arr, dtype=np.float64)

    # Identical 10-fold family-disjoint CV splits as Go Hero v0.2
    folds = np.array([fbl.fold_of_family(fam, 10) for fam in fams], dtype=np.int32)

    X_be = np.column_stack([be_sim, be_mfe])
    X_m0_be = np.hstack([Xb54, X_be])
    X_coff3 = np.column_stack([dg_rna, dg_dna, dg_open])
    # Nonlinear 3-term CRISPRoff SIM approximation: spline basis expansion + ridge
    p_be_struct_oof = np.zeros_like(y)
    p_be_1d_oof = np.zeros_like(y)
    p_m0_be_oof = np.zeros_like(y)
    p_coff_1d_oof = np.zeros_like(y)
    p_coff3_lin_oof = np.zeros_like(y)
    p_coff3_spl_oof = np.zeros_like(y)

    # 3-term additive B-spline features for CRISPRoff_3Term_Spline
    knots_r = np.quantile(dg_rna, np.linspace(0.1, 0.9, 5))
    knots_d = np.quantile(dg_dna, np.linspace(0.1, 0.9, 5))
    knots_o = np.quantile(dg_open, np.linspace(0.1, 0.9, 5))

    def coff_spline_mat(vr: np.ndarray, vd: np.ndarray, vo: np.ndarray) -> np.ndarray:
        cols = [vr, vr ** 2, vd, vd ** 2, vo, vo ** 2]
        for k in knots_r:
            cols.append(np.maximum(0.0, vr - k) ** 3)
        for k in knots_d:
            cols.append(np.maximum(0.0, vd - k) ** 3)
        for k in knots_o:
            cols.append(np.maximum(0.0, vo - k) ** 3)
        return np.column_stack(cols)

    X_coff_spl = coff_spline_mat(dg_rna, dg_dna, dg_open)

    for k in range(10):
        tr = folds != k
        te = folds == k

        mu_be = np.mean(X_be[tr], axis=0)
        sd_be = np.maximum(1e-6, np.std(X_be[tr], axis=0))
        m_be = Ridge(alpha=1.0).fit((X_be[tr] - mu_be) / sd_be, y[tr])
        p_be_struct_oof[te] = m_be.predict((X_be[te] - mu_be) / sd_be)
        p_be_1d_oof[te] = fit_1d_cubic_spline_predict(be_sim[tr], y[tr], be_sim[te], n_knots=7, l2=5.0)

        mu_mb = np.mean(X_m0_be[tr], axis=0)
        sd_mb = np.maximum(1e-6, np.std(X_m0_be[tr], axis=0))
        m_m0be = Ridge(alpha=5.0).fit((X_m0_be[tr] - mu_mb) / sd_mb, y[tr])
        p_m0_be_oof[te] = m_m0be.predict((X_m0_be[te] - mu_mb) / sd_mb)

        p_coff_1d_oof[te] = fit_1d_cubic_spline_predict(-dg_phys[tr], y[tr], -dg_phys[te], n_knots=7, l2=5.0)

        mu_c = np.mean(X_coff3[tr], axis=0)
        sd_c = np.maximum(1e-6, np.std(X_coff3[tr], axis=0))
        m_clin = Ridge(alpha=1.0).fit((X_coff3[tr] - mu_c) / sd_c, y[tr])
        p_coff3_lin_oof[te] = m_clin.predict((X_coff3[te] - mu_c) / sd_c)

        mu_s = np.mean(X_coff_spl[tr], axis=0)
        sd_s = np.maximum(1e-6, np.std(X_coff_spl[tr], axis=0))
        m_cspl = Ridge(alpha=10.0).fit((X_coff_spl[tr] - mu_s) / sd_s, y[tr])
        p_coff3_spl_oof[te] = m_cspl.predict((X_coff_spl[te] - mu_s) / sd_s)

    # Fair within-mm0 CV for physical/structural comparators (trained strictly on mm==0)
    p_be_struct_mm0only = np.zeros_like(y)
    p_m0_be_mm0only = np.zeros_like(y)
    p_coff3_lin_mm0only = np.zeros_like(y)
    p_coff3_spl_mm0only = np.zeros_like(y)
    is_mm0 = mm == 0
    for k in range(10):
        tr0 = (folds != k) & is_mm0
        te0 = (folds == k) & is_mm0
        for Xsrc, dst, alp in (
            (X_be, p_be_struct_mm0only, 1.0),
            (X_m0_be, p_m0_be_mm0only, 5.0),
            (X_coff3, p_coff3_lin_mm0only, 1.0),
            (X_coff_spl, p_coff3_spl_mm0only, 10.0),
        ):
            mu_k = np.mean(Xsrc[tr0], axis=0)
            sd_k = np.maximum(1e-6, np.std(Xsrc[tr0], axis=0))
            mod_k = Ridge(alpha=alp).fit((Xsrc[tr0] - mu_k) / sd_k, y[tr0])
            dst[te0] = mod_k.predict((Xsrc[te0] - mu_k) / sd_k)

    def strat_metrics(pred: np.ndarray) -> dict:
        m0 = mm == 0
        m1 = mm == 1
        m2 = mm == 2
        res = {
            "r2_all": fbl.r2_score(y, pred),
            "spearman_all": float(spearmanr(y, pred).statistic),
            "r2_mm0": fbl.r2_score(y[m0], pred[m0]),
            "spearman_mm0": float(spearmanr(y[m0], pred[m0]).statistic),
            "r2_mm1": fbl.r2_score(y[m1], pred[m1]),
            "spearman_mm1": float(spearmanr(y[m1], pred[m1]).statistic),
            "r2_mm2": fbl.r2_score(y[m2], pred[m2]) if np.sum(m2) > 5 else None,
        }
        return res

    # Zero-shot raw Spearman correlations (no fitted parameters)
    m0 = mm == 0
    m1 = mm == 1
    m2 = mm == 2
    zero_shot = {
        "BridgeEvaluator_RNAforester_sim_rho": {
            "all": float(spearmanr(y, be_sim).statistic),
            "mm0": float(spearmanr(y[m0], be_sim[m0]).statistic),
            "mm1": float(spearmanr(y[m1], be_sim[m1]).statistic),
        },
        "BridgeEvaluator_NegMFE_rho": {
            "all": float(spearmanr(y, -be_mfe).statistic),
            "mm0": float(spearmanr(y[m0], -be_mfe[m0]).statistic),
            "mm1": float(spearmanr(y[m1], -be_mfe[m1]).statistic),
        },
        "CRISPRoff_Unfitted_NegDGphys_rho": {
            "all": float(spearmanr(y, -dg_phys).statistic),
            "mm0": float(spearmanr(y[m0], -dg_phys[m0]).statistic),
            "mm1": float(spearmanr(y[m1], -dg_phys[m1]).statistic),
            "mm2": float(spearmanr(y[m2], -dg_phys[m2]).statistic) if np.sum(m2) > 5 else None,
        },
    }

    # Family-clustered bootstrap comparisons vs Hero v0.2
    mask_all = np.ones(len(y), dtype=bool)
    comparisons_vs_hero = {
        "Hero_minus_BridgeEvaluator_StructOnly": {
            "all": fbl.family_bootstrap_delta_ci(y, p_hero, p_be_struct_oof, fams, mask_all),
            "mm0": fbl.family_bootstrap_delta_ci(y, p_hero, p_be_struct_oof, fams, m0),
        },
        "Hero_minus_M0_Plus_BridgeEvaluator": {
            "all": fbl.family_bootstrap_delta_ci(y, p_hero, p_m0_be_oof, fams, mask_all),
            "mm0": fbl.family_bootstrap_delta_ci(y, p_hero, p_m0_be_oof, fams, m0),
            "mm1": fbl.family_bootstrap_delta_ci(y, p_hero, p_m0_be_oof, fams, m1),
        },
        "Hero_minus_CRISPRoff_3Term_Linear": {
            "all": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_lin_oof, fams, mask_all),
            "mm0": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_lin_oof, fams, m0),
            "mm1": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_lin_oof, fams, m1),
        },
        "Hero_minus_CRISPRoff_3Term_Spline": {
            "all": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_spl_oof, fams, mask_all),
            "mm0": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_spl_oof, fams, m0),
            "mm1": fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_spl_oof, fams, m1),
        },
    }

    # Practical wet-lab top-K CPM enrichment on mm=0 (100% DEV)
    wetlab_mm0 = fbl.top_k_enrichment_summary(
        y[m0],
        {
            "BiophysSIM_Hero_v02": p_hero[m0],
            "M0_B54_Base": p_m0[m0],
            "M0_Plus_BridgeEvaluator": p_m0_be_oof[m0],
            "CRISPRoff_3Term_Spline": p_coff3_spl_oof[m0],
            "CRISPRoff_Unfitted_NegDGphys": -dg_phys[m0],
            "BridgeEvaluator_RNAforester_Sim": be_sim[m0],
        },
    )

    return {
        "screen": screen,
        "n_dev": int(len(y)),
        "n_unique_brna177": int(len(rf_cache)),
        "zero_shot_spearman": zero_shot,
        "cv_10fold": {
            "Hero_v02": strat_metrics(p_hero),
            "M0_B54_Base": strat_metrics(p_m0),
            "BridgeEvaluator_RNAforester_1DSpline": strat_metrics(p_be_1d_oof),
            "BridgeEvaluator_StructOnly_Ridge": strat_metrics(p_be_struct_oof),
            "M0_Plus_BridgeEvaluator": strat_metrics(p_m0_be_oof),
            "CRISPRoff_1D_NegDGphys_Spline": strat_metrics(p_coff_1d_oof),
            "CRISPRoff_3Term_Linear": strat_metrics(p_coff3_lin_oof),
            "CRISPRoff_3Term_Spline": strat_metrics(p_coff3_spl_oof),
            "WithinMM0_BridgeEvaluator_StructOnly": {"r2_mm0": fbl.r2_score(y[m0], p_be_struct_mm0only[m0]), "spearman_mm0": float(spearmanr(y[m0], p_be_struct_mm0only[m0]).statistic)},
            "WithinMM0_M0_Plus_BridgeEvaluator": {"r2_mm0": fbl.r2_score(y[m0], p_m0_be_mm0only[m0]), "spearman_mm0": float(spearmanr(y[m0], p_m0_be_mm0only[m0]).statistic)},
            "WithinMM0_CRISPRoff_3Term_Linear": {"r2_mm0": fbl.r2_score(y[m0], p_coff3_lin_mm0only[m0]), "spearman_mm0": float(spearmanr(y[m0], p_coff3_lin_mm0only[m0]).statistic)},
            "WithinMM0_CRISPRoff_3Term_Spline": {"r2_mm0": fbl.r2_score(y[m0], p_coff3_spl_mm0only[m0]), "spearman_mm0": float(spearmanr(y[m0], p_coff3_spl_mm0only[m0]).statistic)},
        },
        "hero_delta_r2_bootstrap_1000": {
            **{
                k: {subk: {"delta": v[0], "ci95_lo": v[1], "ci95_hi": v[2]} for subk, v in d.items()}
                for k, d in comparisons_vs_hero.items()
            },
            "Hero_minus_WithinMM0_M0_Plus_BridgeEvaluator": {
                "mm0": {"delta": (x := fbl.family_bootstrap_delta_ci(y, p_hero, p_m0_be_mm0only, fams, m0))[0], "ci95_lo": x[1], "ci95_hi": x[2]}
            },
            "Hero_minus_WithinMM0_CRISPRoff_3Term_Spline": {
                "mm0": {"delta": (x2 := fbl.family_bootstrap_delta_ci(y, p_hero, p_coff3_spl_mm0only, fams, m0))[0], "ci95_lo": x2[1], "ci95_hi": x2[2]}
            },
        },
        "wetlab_top_k_mm0_cpm_enrichment": wetlab_mm0,
        "compute_sec": time.time() - t0,
    }


def main() -> None:
    t0 = time.time()
    assert_vault_locked()
    manifest = json.loads((PROC / "feature_blocks.json").read_text())
    t_res = eval_screen_baselines("target", manifest)
    d_res = eval_screen_baselines("donor", manifest)
    out = {
        "target_dev": t_res,
        "donor_dev": d_res,
        "total_compute_sec": time.time() - t0,
    }
    out_path = WS / "results" / "v03_field_baselines.json"
    out_path.write_text(json.dumps(out, indent=2))

    print("=== v0.3 FIELD BASELINES SUMMARY (DEV) ===")
    for sc, r in (("target", t_res), ("donor", d_res)):
        cv = r["cv_10fold"]
        print(f"[{sc}] Hero mm0={cv['Hero_v02']['r2_mm0']:.4f} | M0+BE={cv['M0_Plus_BridgeEvaluator']['r2_mm0']:.4f} | "
              f"BE_Struct={cv['BridgeEvaluator_StructOnly_Ridge']['r2_mm0']:.4f} | "
              f"CRISPRoff_3T_Lin={cv['CRISPRoff_3Term_Linear']['r2_mm0']:.4f} | "
              f"CRISPRoff_3T_Spl={cv['CRISPRoff_3Term_Spline']['r2_mm0']:.4f}")
        print(f"    all: Hero={cv['Hero_v02']['r2_all']:.4f} | BE={cv['BridgeEvaluator_StructOnly_Ridge']['r2_all']:.4f} | "
              f"M0+BE={cv['M0_Plus_BridgeEvaluator']['r2_all']:.4f} | COff3T_Spl={cv['CRISPRoff_3Term_Spline']['r2_all']:.4f}")
        wl = r["wetlab_top_k_mm0_cpm_enrichment"]
        h_wl = wl["methods"]["BiophysSIM_Hero_v02"]
        be_wl = wl["methods"]["BridgeEvaluator_RNAforester_Sim"]
        print(f"    Wet-lab Top-1/20 fold vs random={h_wl['pool20_pick_top1_fold_vs_random']:.2f}x (dead={h_wl['pool20_pick_top1_dead_frac']*100:.1f}% vs random={wl['baseline_dead_guide_frac']*100:.1f}%, BE_RF={be_wl['pool20_pick_top1_fold_vs_random']:.2f}x)")
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
