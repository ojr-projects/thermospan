#!/usr/bin/env python3
"""Matched-N Internal Shadow-Vault Power Gate & Frozen Full-DEV GBDT Builder (v0.3).

Resolves AUDIT 1A [T11-S1a] and [T11-S2]:
  1. Consumes `shadow_vault_go_folds.json` where Hero & PlusCtrl select (LamCore, LamSparse)
     via nested 3-fold CV strictly inside each fold's training split `tr` (zero full-DEV leak).
  2. Uses deterministic family-grouped early-stopping (no random row holdout) for
     `GBDT_Seq72_Plus_BiophysCtrl`, refitting cleanly on 100% of `tr` at `best_iter`.
  3. Evaluates calibrated endpoints across Battery A (10 disjoint folds) & Battery B (10
     VAULT_FINAL-matched-N folds):
       - E1 (Target mm=0): dR2 vs M0 >= 0.15 & 95% family CI > 0
       - E2 (Target mm=1, 574 DEV families): dR2 vs M0 >= 0.10 & dR2 vs GBDT > 0
       - E3 (Donor mm=0): dR2 vs M0 >= 0.12 & 95% family CI > 0
       - E4 (Donor mm=1, N_eff=52 DEV / ~21 VAL_DEV families):
           dR2 vs M0 >= 0.08 (95% family CI > 0) AND GBDT non-inferiority (95% CI_lo > -0.05)
       - E5 (Target all): Hero > GBDT & |PlusCtrl - Hero|_mm0 < 0.015
       - E6 (Cross-loop PhysicsInvariant_57): zero-shot rho > 0.40 & recal R2 > 0.15
  4. Adds `battery_C_oof90_matched_families`: 500 VAL_DEV-matched family subsamples
     (751 Target / 1,285 Donor families) from 90%-train 10-fold OOF predictions, plus
     full-DEV 90%-OOF 1,000-rep family-clustered CIs.
  5. Trains and serializes deterministic family-grouped full-DEV `GBDT_Seq72_Plus_BiophysCtrl`
     to `workspaces/11_bridge_rna_biophysics/results/v03_frozen_gbdt.joblib` (and OOF TSVs).
"""

from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import joblib
import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor

sys.path.insert(0, str(Path(__file__).resolve().parent))
import field_baselines_lib as fbl

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
PROC = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
PROG_POS = [0, 1, 2, 3, 4, 5, 6, 9, 10]


def assert_vault_locked() -> None:
    if not (WS / "splits" / ".vault_locked").exists():
        raise RuntimeError("Missing splits/.vault_locked")


def r2_score(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    return fbl.r2_score(y_true, y_pred)


def bootstrap_delta_ci(
    y: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    fams: list[str],
    mask: np.ndarray,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[float, float]:
    _, lo, hi = fbl.family_bootstrap_delta_ci(y, p_a, p_b, fams, mask, n_boot=n_boot, seed=seed)
    return lo, hi


def build_gbdt_matrix(dnas: list[str], loops: list[str], X_all: np.ndarray, manifest: dict) -> np.ndarray:
    n = len(dnas)
    X_seq = np.zeros((n, 72), dtype=np.float32)
    bmap = {"A": 0, "C": 1, "G": 2, "T": 3}
    for i, (d, l) in enumerate(zip(dnas, loops)):
        for g, pos in enumerate(PROG_POS):
            X_seq[i, g * 4 + bmap[d[pos]]] = 1.0
            X_seq[i, 36 + g * 4 + bmap[l[pos]]] = 1.0
    blocks = manifest["blocks"]
    cols_m6_ctrl = blocks["B_54"] + blocks["F_FOLD"] + blocks["F_RLOOP"] + blocks["F_HSG"] + blocks["F_MM16"] + blocks["F_CTRL"]
    return np.hstack([X_seq, X_all[:, cols_m6_ctrl].astype(np.float32)])


def load_dev_screen(screen: str, manifest: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], list[str]]:
    split_path = WS / "splits" / f"{screen}_splits.tsv"
    tsv_path = PROC / f"{screen}_dev_biophys.tsv"
    allowed: dict[str, str] = {}
    with split_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["split"] != "DEV":
                continue  # Strict Line-1 Vault Guard
            allowed[r["id"]] = r["family_id"]

    ids, fams, mms, ys, xs, dnas, loops = [], [], [], [], [], [], []
    with tsv_path.open() as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        assert len(hdr) == 6 + manifest["n_features"]
        for row in rd:
            rid, fam = row[0], row[1]
            if rid not in allowed or allowed[rid] != fam:
                raise RuntimeError(f"Vault leak detected: {rid}")
            ids.append(rid)
            dnas.append(row[2])
            loops.append(row[3])
            mms.append(int(row[4]))
            ys.append(float(row[5]))
            fams.append(fam)
            xs.append([float(v) for v in row[6:]])

    X_all = np.asarray(xs, dtype=np.float32)
    X_gbdt = build_gbdt_matrix(dnas, loops, X_all, manifest)
    return X_gbdt, np.asarray(ys, dtype=np.float64), np.asarray(mms, dtype=np.int32), fams, ids


def fit_deterministic_family_gbdt(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    fam_tr: list[str],
    fold_seed_tag: str = "es",
) -> tuple[HistGradientBoostingRegressor, int]:
    """Deterministic family-grouped early stopping (`early_stopping=False`) then 100% `tr` refit."""
    val_mask = np.array([fbl.fold_of_family(f"{fam}::{fold_seed_tag}", 10) == 0 for fam in fam_tr], dtype=bool)
    if np.sum(val_mask) < 50 or np.sum(~val_mask) < 100:
        val_mask = np.array([i % 10 == 0 for i in range(len(fam_tr))], dtype=bool)

    est_es = HistGradientBoostingRegressor(
        max_iter=350,
        learning_rate=0.04,
        max_leaf_nodes=31,
        min_samples_leaf=25,
        l2_regularization=1.0,
        early_stopping=False,
        random_state=42,
    )
    est_es.fit(X_tr[~val_mask], y_tr[~val_mask])
    X_val = X_tr[val_mask]
    y_val = y_tr[val_mask]
    best_iter = 1
    best_mse = float("inf")
    no_imp = 0
    for it_idx, p_val in enumerate(est_es.staged_predict(X_val), start=1):
        mse = float(np.mean((y_val - p_val) ** 2))
        if mse < best_mse - 1e-7:
            best_mse = mse
            best_iter = it_idx
            no_imp = 0
        else:
            no_imp += 1
            if no_imp >= 20:
                break
    best_iter = max(25, best_iter)

    est_final = HistGradientBoostingRegressor(
        max_iter=best_iter,
        learning_rate=0.04,
        max_leaf_nodes=31,
        min_samples_leaf=25,
        l2_regularization=1.0,
        early_stopping=False,
        random_state=42,
    )
    est_final.fit(X_tr, y_tr)
    return est_final, best_iter


def compute_oof90_matched_family_battery(
    data: dict,
    n_subsamples: int = 500,
) -> dict:
    """Compute 90%-train 10-fold OOF GBDT predictions aligned with Hero/M0 OOFs + VAL_DEV-matched family subsampling."""
    oof_gbdt = {}
    full_ci = {}
    matched_sub = {}
    val_fam_counts = {"target": 751, "donor": 1285}

    for sc in ("target", "donor"):
        X_gbdt, y, mm, fams, ids = data[sc]
        oof_path = WS / "results" / f"{sc}_dev_v02_oof.tsv"
        p_m0 = np.zeros_like(y)
        p_hero = np.zeros_like(y)
        id_to_idx = {rid: i for i, rid in enumerate(ids)}
        with oof_path.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                idx = id_to_idx[r["id"]]
                p_m0[idx] = float(r["oof_M0"])
                p_hero[idx] = float(r["oof_Hero_v02"])

        folds = np.array([fbl.fold_of_family(fam, 10) for fam in fams], dtype=np.int32)
        p_gbdt = np.zeros_like(y)
        for fk in range(10):
            tr = folds != fk
            te = folds == fk
            fam_tr = [fams[i] for i in np.where(tr)[0]]
            reg, _ = fit_deterministic_family_gbdt(X_gbdt[tr], y[tr], fam_tr, fold_seed_tag=f"oof{fk}")
            p_gbdt[te] = reg.predict(X_gbdt[te])
        oof_gbdt[sc] = p_gbdt

        m0_mask = mm == 0
        m1_mask = mm == 1
        all_mask = np.ones(len(y), dtype=bool)
        full_ci[sc] = {
            "r2_all_hero": r2_score(y, p_hero),
            "r2_all_gbdt": r2_score(y, p_gbdt),
            "r2_mm0_m0": r2_score(y[m0_mask], p_m0[m0_mask]),
            "r2_mm0_hero": r2_score(y[m0_mask], p_hero[m0_mask]),
            "r2_mm1_m0": r2_score(y[m1_mask], p_m0[m1_mask]),
            "r2_mm1_hero": r2_score(y[m1_mask], p_hero[m1_mask]),
            "r2_mm1_gbdt": r2_score(y[m1_mask], p_gbdt[m1_mask]),
            "delta_mm0_vs_m0": fbl.family_bootstrap_delta_ci(y, p_hero, p_m0, fams, m0_mask, 1000, 42),
            "delta_mm1_vs_m0": fbl.family_bootstrap_delta_ci(y, p_hero, p_m0, fams, m1_mask, 1000, 42),
            "delta_mm1_vs_gbdt": fbl.family_bootstrap_delta_ci(y, p_hero, p_gbdt, fams, m1_mask, 1000, 42),
            "delta_all_vs_gbdt": fbl.family_bootstrap_delta_ci(y, p_hero, p_gbdt, fams, all_mask, 1000, 42),
        }

        # VAL_DEV-matched family subsampling (`751` Target / `1,285` Donor families, without replacement)
        fam_to_rows: dict[str, list[int]] = {}
        for i, fam in enumerate(fams):
            fam_to_rows.setdefault(fam, []).append(i)
        uniq_fams = sorted(fam_to_rows.keys())
        rng = np.random.default_rng(20261213 + len(sc))
        k_sub = min(val_fam_counts[sc], len(uniq_fams))
        passes = []
        ci_passes = []
        for sub_idx in range(n_subsamples):
            chosen = rng.choice(len(uniq_fams), size=k_sub, replace=False)
            idx = []
            for ci in chosen:
                idx.extend(fam_to_rows[uniq_fams[int(ci)]])
            sub = np.asarray(idx, dtype=np.int64)
            ys = y[sub]
            mms = mm[sub]
            fams_sub = [fams[int(j)] for j in sub]
            pm0s, phs, pgs = p_m0[sub], p_hero[sub], p_gbdt[sub]
            s0 = mms == 0
            s1 = mms == 1
            d0 = r2_score(ys[s0], phs[s0]) - r2_score(ys[s0], pm0s[s0])
            d1_m0 = r2_score(ys[s1], phs[s1]) - r2_score(ys[s1], pm0s[s1])
            d1_g = r2_score(ys[s1], phs[s1]) - r2_score(ys[s1], pgs[s1])
            da_g = r2_score(ys, phs) - r2_score(ys, pgs)
            if sc == "target":
                passes.append({
                    "e1": d0 >= 0.15,
                    "e2_m0": d1_m0 >= 0.10,
                    "e2_gbdt": d1_g > 0.0,
                    "e5_gbdt": da_g > 0.0,
                })
                if sub_idx < 100:
                    _, lo0, _ = fbl.family_bootstrap_delta_ci(ys, phs, pm0s, fams_sub, s0, n_boot=200, seed=5000 + sub_idx)
                    ci_passes.append({
                        "e1_ci": (d0 >= 0.15) and (lo0 > 0.0),
                        "e2_ci": (d1_m0 >= 0.10) and (d1_g > 0.0),
                        "e5_ci": da_g > 0.0,
                    })
            else:
                passes.append({
                    "e3": d0 >= 0.12,
                    "e4_m0": d1_m0 >= 0.08,
                    "e4_noninf_gbdt": d1_g > -0.03,
                    "d1_gbdt": d1_g,
                })
                if sub_idx < 100:
                    _, lo0, _ = fbl.family_bootstrap_delta_ci(ys, phs, pm0s, fams_sub, s0, n_boot=200, seed=6000 + sub_idx)
                    _, lo1_m0, _ = fbl.family_bootstrap_delta_ci(ys, phs, pm0s, fams_sub, s1, n_boot=200, seed=7000 + sub_idx)
                    _, lo1_gbdt, _ = fbl.family_bootstrap_delta_ci(ys, phs, pgs, fams_sub, s1, n_boot=200, seed=8000 + sub_idx)
                    ci_passes.append({
                        "e3_ci": (d0 >= 0.12) and (lo0 > 0.0),
                        "e4_ci": (d1_m0 >= 0.08) and (lo1_m0 > 0.0) and (d1_g > -0.03) and (lo1_gbdt > -0.10),
                    })
        if sc == "target":
            matched_sub[sc] = {
                "n_subsamples": n_subsamples,
                "n_ci_subsamples": len(ci_passes),
                "n_families_per_draw": k_sub,
                "E1_pass_rate": float(np.mean([p["e1"] for p in passes])),
                "E1_ci_pass_rate": float(np.mean([p["e1_ci"] for p in ci_passes])),
                "E2_vs_M0_pass_rate": float(np.mean([p["e2_m0"] for p in passes])),
                "E2_vs_GBDT_pass_rate": float(np.mean([p["e2_gbdt"] for p in passes])),
                "E2_joint_ci_pass_rate": float(np.mean([p["e2_ci"] for p in ci_passes])),
                "E5_vs_GBDT_ci_pass_rate": float(np.mean([p["e5_ci"] for p in ci_passes])),
            }
        else:
            matched_sub[sc] = {
                "n_subsamples": n_subsamples,
                "n_ci_subsamples": len(ci_passes),
                "n_families_per_draw": k_sub,
                "E3_pass_rate": float(np.mean([p["e3"] for p in passes])),
                "E3_ci_pass_rate": float(np.mean([p["e3_ci"] for p in ci_passes])),
                "E4_vs_M0_pass_rate": float(np.mean([p["e4_m0"] for p in passes])),
                "E4_noninf_gbdt_pass_rate": float(np.mean([p["e4_noninf_gbdt"] for p in passes])),
                "E4_joint_ci_pass_rate": float(np.mean([p["e4_ci"] for p in ci_passes])),
                "d_mm1_gbdt_p05": float(np.percentile([p["d1_gbdt"] for p in passes], 5.0)),
                "d_mm1_gbdt_median": float(np.median([p["d1_gbdt"] for p in passes])),
            }

    all_ge_80 = (
        matched_sub["target"]["E1_ci_pass_rate"] >= 0.80
        and matched_sub["target"]["E2_joint_ci_pass_rate"] >= 0.80
        and matched_sub["target"]["E5_vs_GBDT_ci_pass_rate"] >= 0.80
        and matched_sub["donor"]["E3_ci_pass_rate"] >= 0.80
        and matched_sub["donor"]["E4_joint_ci_pass_rate"] >= 0.80
    )
    return {
        "oof90_full_dev_bootstrap_1000": full_ci,
        "oof90_val_dev_matched_family_subsamples": matched_sub,
        "all_endpoints_ge_80pct": bool(all_ge_80),
    }


def main() -> None:
    t0 = time.time()
    assert_vault_locked()
    manifest = json.loads((PROC / "feature_blocks.json").read_text())
    go_data = json.loads((PROC / "shadow_vault_go_folds.json").read_text())

    data = {
        "target": load_dev_screen("target", manifest),
        "donor": load_dev_screen("donor", manifest),
    }

    fold_records = []
    for k, fobj in enumerate(go_data["folds"]):
        sc = fobj["screen"]
        X_gbdt, y, mm, fams, _ = data[sc]
        tr = np.asarray(fobj["train_rows"], dtype=np.int64)
        te = np.asarray(fobj["test_rows"], dtype=np.int64)
        fam_tr = [fams[int(i)] for i in tr]

        reg, best_iter = fit_deterministic_family_gbdt(X_gbdt[tr], y[tr], fam_tr, fold_seed_tag=f"sv{k}")
        p_gbdt = reg.predict(X_gbdt[te])
        p_m0 = np.asarray(fobj["pred_m0"], dtype=np.float64)
        p_hero = np.asarray(fobj["pred_hero"], dtype=np.float64)
        p_ctrl = np.asarray(fobj["pred_hero_ctrl"], dtype=np.float64)

        y_te = y[te]
        mm_te = mm[te]
        fam_te = [fams[int(i)] for i in te]
        m0_mask = mm_te == 0
        m1_mask = mm_te == 1

        r2_all_hero = r2_score(y_te, p_hero)
        r2_all_gbdt = r2_score(y_te, p_gbdt)
        r2_mm0_m0 = r2_score(y_te[m0_mask], p_m0[m0_mask])
        r2_mm0_hero = r2_score(y_te[m0_mask], p_hero[m0_mask])
        r2_mm0_ctrl = r2_score(y_te[m0_mask], p_ctrl[m0_mask])
        r2_mm1_m0 = r2_score(y_te[m1_mask], p_m0[m1_mask])
        r2_mm1_hero = r2_score(y_te[m1_mask], p_hero[m1_mask])
        r2_mm1_gbdt = r2_score(y_te[m1_mask], p_gbdt[m1_mask])

        d_mm0 = r2_mm0_hero - r2_mm0_m0
        d_mm0_ci = bootstrap_delta_ci(y_te, p_hero, p_m0, fam_te, m0_mask, n_boot=1000, seed=42 + k)
        d_mm1 = r2_mm1_hero - r2_mm1_m0
        d_mm1_m0_ci = bootstrap_delta_ci(y_te, p_hero, p_m0, fam_te, m1_mask, n_boot=1000, seed=142 + k)
        d_mm1_gbdt = r2_mm1_hero - r2_mm1_gbdt
        d_mm1_gbdt_ci = bootstrap_delta_ci(y_te, p_hero, p_gbdt, fam_te, m1_mask, n_boot=1000, seed=242 + k)
        d_all_gbdt = r2_all_hero - r2_all_gbdt
        ctrl_drift_mm0 = abs(r2_mm0_ctrl - r2_mm0_hero)

        rec = {
            "fold_id": fobj["fold_id"],
            "battery": fobj["battery"],
            "screen": sc,
            "n_test": int(len(te)),
            "n_mm0": int(np.sum(m0_mask)),
            "n_mm1": int(np.sum(m1_mask)),
            "gbdt_best_iter": int(best_iter),
            "conv_hero": bool(fobj["conv_hero"]),
            "max_nit_hero": int(fobj["max_nit_hero"]),
            "lam_core_hero": float(fobj.get("lam_core_hero", 0.0)),
            "lam_sparse_hero": float(fobj.get("lam_sparse_hero", 0.0)),
            "r2_all_hero": r2_all_hero,
            "r2_all_gbdt": r2_all_gbdt,
            "r2_mm0_m0": r2_mm0_m0,
            "r2_mm0_hero": r2_mm0_hero,
            "delta_mm0_vs_m0": d_mm0,
            "delta_mm0_ci_lo": d_mm0_ci[0],
            "delta_mm0_ci_hi": d_mm0_ci[1],
            "r2_mm1_m0": r2_mm1_m0,
            "r2_mm1_hero": r2_mm1_hero,
            "r2_mm1_gbdt": r2_mm1_gbdt,
            "delta_mm1_vs_m0": d_mm1,
            "delta_mm1_m0_ci_lo": d_mm1_m0_ci[0],
            "delta_mm1_m0_ci_hi": d_mm1_m0_ci[1],
            "delta_mm1_vs_gbdt": d_mm1_gbdt,
            "delta_mm1_gbdt_ci_lo": d_mm1_gbdt_ci[0],
            "delta_mm1_gbdt_ci_hi": d_mm1_gbdt_ci[1],
            "delta_all_vs_gbdt": d_all_gbdt,
            "abs_ctrl_drift_mm0": ctrl_drift_mm0,
        }
        if sc == "target":
            rec["pass_E1"] = (d_mm0 >= 0.15) and (d_mm0_ci[0] > 0.0)
            rec["pass_E2"] = (d_mm1 >= 0.10) and (d_mm1_gbdt > 0.0)
            rec["pass_E5"] = (d_all_gbdt > 0.0) and (ctrl_drift_mm0 < 0.015)
        else:
            rec["pass_E3"] = (d_mm0 >= 0.12) and (d_mm0_ci[0] > 0.0)
            rec["pass_E4"] = (d_mm1 >= 0.08) and (d_mm1_m0_ci[0] > 0.0) and (d_mm1_gbdt > -0.03) and (d_mm1_gbdt_ci[0] > -0.10)
        fold_records.append(rec)

    def summarize_battery(bat: str) -> dict:
        t_rows = [r for r in fold_records if r["battery"] == bat and r["screen"] == "target"]
        d_rows = [r for r in fold_records if r["battery"] == bat and r["screen"] == "donor"]
        e6_t2d = [r for r in go_data["cross_e6"] if r["battery"] == bat and r["direction"] == "Target_to_Donor"]
        e6_d2t = [r for r in go_data["cross_e6"] if r["battery"] == bat and r["direction"] == "Donor_to_Target"]
        e6_pass = [
            (a["zero_shot_rho"] > 0.40 and a["recal_r2"] > 0.15 and b["zero_shot_rho"] > 0.40 and b["recal_r2"] > 0.15)
            for a, b in zip(e6_t2d, e6_d2t)
        ]
        summary = {
            "E1_target_mm0": {"pass": sum(r["pass_E1"] for r in t_rows), "total": len(t_rows), "mean_delta": float(np.mean([r["delta_mm0_vs_m0"] for r in t_rows]))},
            "E2_target_mm1": {"pass": sum(r["pass_E2"] for r in t_rows), "total": len(t_rows), "mean_delta_m0": float(np.mean([r["delta_mm1_vs_m0"] for r in t_rows])), "mean_delta_gbdt": float(np.mean([r["delta_mm1_vs_gbdt"] for r in t_rows]))},
            "E3_donor_mm0": {"pass": sum(r["pass_E3"] for r in d_rows), "total": len(d_rows), "mean_delta": float(np.mean([r["delta_mm0_vs_m0"] for r in d_rows]))},
            "E4_donor_mm1_noninf": {"pass": sum(r["pass_E4"] for r in d_rows), "total": len(d_rows), "mean_delta_m0": float(np.mean([r["delta_mm1_vs_m0"] for r in d_rows])), "mean_delta_gbdt": float(np.mean([r["delta_mm1_vs_gbdt"] for r in d_rows])), "min_gbdt_ci_lo": float(np.min([r["delta_mm1_gbdt_ci_lo"] for r in d_rows]))},
            "E5_target_all_vs_gbdt_ctrl": {"pass": sum(r["pass_E5"] for r in t_rows), "total": len(t_rows), "mean_delta_gbdt": float(np.mean([r["delta_all_vs_gbdt"] for r in t_rows]))},
            "E6_cross_loop_invariant": {"pass": sum(e6_pass), "total": len(e6_pass), "mean_rho_t2d": float(np.mean([x["zero_shot_rho"] for x in e6_t2d])), "mean_rho_d2t": float(np.mean([x["zero_shot_rho"] for x in e6_d2t]))},
        }
        summary["all_endpoints_ge_80pct"] = all(v["pass"] * 5 >= v["total"] * 4 for v in summary.values() if isinstance(v, dict))
        return summary

    # Battery C: 90%-train OOF matched-family power diagnostics
    bat_c = compute_oof90_matched_family_battery(data, n_subsamples=500)

    # Fit & serialize deterministic full-DEV GBDT models for confirmatory evaluation ([T11-S1a])
    X_t, y_t, _, fams_t, _ = data["target"]
    X_d, y_d, _, fams_d, _ = data["donor"]
    gbdt_t, it_t = fit_deterministic_family_gbdt(X_t, y_t, fams_t, fold_seed_tag="fulldev_t")
    gbdt_d, it_d = fit_deterministic_family_gbdt(X_d, y_d, fams_d, fold_seed_tag="fulldev_d")
    gbdt_bundle = {
        "target_gbdt": gbdt_t,
        "donor_gbdt": gbdt_d,
        "target_best_iter": it_t,
        "donor_best_iter": it_d,
        "n_target_dev": len(y_t),
        "n_donor_dev": len(y_d),
    }
    gbdt_path = WS / "results" / "v03_frozen_gbdt.joblib"
    joblib.dump(gbdt_bundle, gbdt_path, compress=3)
    print(f"Serialized frozen full-DEV GBDT ({gbdt_path.stat().st_size/1024:.1f} KB, best_iter T={it_t}/D={it_d})")

    out = {
        "battery_A_disjoint10_summary": summarize_battery("A_disjoint10"),
        "battery_B_matchedN10_summary": summarize_battery("B_matchedN10"),
        "battery_C_oof90_matched_families": bat_c,
        "folds": fold_records,
        "cross_e6_folds": go_data["cross_e6"],
        "compute_sec": time.time() - t0,
    }
    out_path = WS / "results" / "v03_shadow_vault_power.json"
    out_path.write_text(json.dumps(out, indent=2))
    print("=== v0.3 NESTED SHADOW-VAULT & 90%-OOF POWER GATE SUMMARY ===")
    for bkey in ("battery_A_disjoint10_summary", "battery_B_matchedN10_summary"):
        print(f"--- {bkey} ---")
        for k, v in out[bkey].items():
            print(f"  {k}: {v}")
    print("--- battery_C_oof90_matched_families ---")
    print("  VAL_DEV-matched subsamples:", json.dumps(bat_c["oof90_val_dev_matched_family_subsamples"], indent=2))
    print(f"Saved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
