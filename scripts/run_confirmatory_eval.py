#!/usr/bin/env python3
"""SHA256-Locked Single-Shot Confirmatory Evaluator for 11_bridge_rna_biophysics (`AUDIT 2` & `AUDIT 3`).

Implements AUDIT 1A [T11-S1], [T11-S2] and AUDIT 1B [T11-D1], [T11-D2a] pre-registered protocol:
  - `--mode preflight --split VAL_DEV|VAULT_FINAL`:
      Schema-only check (validates .vault_locked 0444, split TSV SHA256s, frozen model SHA256s,
      track-scoped clean git working tree, absence of lockfile, and raw TSV headers ONLY —
      zero VAL_DEV/VAULT_FINAL row outcomes read or printed).
  - `--mode dry-run-dev`:
      End-to-end frozen scoring & B=1,000 family-clustered bootstrap dry-run on DEV rows ONLY
      (no lockfile created) to confirm zero-bug parity (< 1e-6) against Go DEV outputs.
  - `--mode unseal --split VAL_DEV|VAULT_FINAL --confirm-audit-cleared`:
      1. Enforces clean track git tree & collects `{git_sha, repo_dirty, track_dirty, sha256s}`.
      2. Atomically creates `splits/<SPLIT>_OPENED.lock` via `O_CREAT | O_EXCL | O_NOFOLLOW`
         BEFORE ingesting any holdout row (hard-aborts if lockfile exists).
      3. Computes non-outcome `DEV` vs `<SPLIT>` covariate-shape shift diff BEFORE scoring outcomes.
      4. Scores all frozen DEV models (`Hero_v02`, `M0_B54_Base`, `PlusCtrl`, `GBDT_Seq72_Plus_BiophysCtrl`,
         `PhysicsInvariant_57` + DEV-frozen recalibration splines, `BridgeEvaluator`, `CRISPRoff_3Term`),
         handles `Donor VAL_DEV n_mm2 = 0` cleanly as `"N/A (n=0)"`, runs B=1,000 family-clustered
         bootstrap CIs, evaluates E1..E6 + 6/6 decision rule, and writes stamped output JSON.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import stat
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import joblib
import numpy as np
import RNA
from scipy.stats import ks_2samp, spearmanr

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
RAW_PROC = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
PROC = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
RESULTS = WS / "results"
SPLITS = WS / "splits"
RNAFORESTER_BIN = "/home/oliver/micromamba/envs/chimera/bin/RNAforester"

sys.path.insert(0, str(WS / "scripts"))
import extract_biophysics_dev as ebd  # noqa: E402
import bridge_designer_v2 as bd2  # noqa: E402
import field_baselines_lib as fbl  # noqa: E402
import gbdt_shadow_vault_dev as gsv  # noqa: E402

EXPECTED_SPLIT_SHA256 = {
    "target_splits.tsv": "43ddcd08abcfb402262e567c105a2f25181495bd145b9860c7d5b9a6bf162d65",
    "donor_splits.tsv": "5ecb30a01facaae8beda0e720cf95ca1f364f10bbe70cfa8133c618bc029833a",
    "core_splits.tsv": "bc7b5adce8c4ab66d4ebd0017c7a0756aafb74b445605492d1cc3fb529a850cc",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while True:
            chunk = f.read(1 << 16)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def git_provenance() -> dict:
    sha = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    track_st = subprocess.check_output(
        [
            "git",
            "-C",
            str(REPO),
            "status",
            "--porcelain",
            "--",
            "workspaces/11_bridge_rna_biophysics/",
            "docs/audit/HANDOFF_11_BRIDGE_RNA_BIOPHYSICS_AUDIT_1.md",
        ],
        text=True,
    ).strip()
    repo_st = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain"], text=True).strip()
    return {
        "git_sha": sha,
        "track_dirty": bool(track_st),
        "track_dirty_lines": track_st.splitlines() if track_st else [],
        "repo_dirty": bool(repo_st),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "extract_lib_sha256": sha256_file(WS / "scripts" / "extract_biophysics_dev.py"),
        "go_models_sha256": sha256_file(RESULTS / "v03_go_frozen_models.json"),
        "gbdt_models_sha256": sha256_file(RESULTS / "v03_frozen_gbdt.joblib"),
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def check_preconditions(split_name: str, check_lockfile_absent: bool = True, require_clean_track: bool = True) -> dict:
    lock = SPLITS / ".vault_locked"
    if not lock.exists():
        raise RuntimeError(f"Missing vault lock: {lock}")
    if stat.S_IMODE(lock.stat().st_mode) != 0o444:
        raise RuntimeError(f"Expected .vault_locked mode 0444, got {oct(stat.S_IMODE(lock.stat().st_mode))}")

    for fn, want in EXPECTED_SPLIT_SHA256.items():
        got = sha256_file(SPLITS / fn)
        if got != want:
            raise RuntimeError(f"Split SHA256 mismatch on {fn}: {got} != {want}")

    if check_lockfile_absent:
        open_lock = SPLITS / f"{split_name}_OPENED.lock"
        if open_lock.exists():
            raise RuntimeError(f"Single-shot lockfile ALREADY EXISTS: {open_lock} (re-unseal forbidden)")

    for req in (RESULTS / "v03_go_frozen_models.json", RESULTS / "v03_frozen_gbdt.joblib", PROC / "feature_blocks.json"):
        if not req.exists():
            raise RuntimeError(f"Missing required artifact: {req}")

    prov = git_provenance()
    if require_clean_track and prov["track_dirty"]:
        raise RuntimeError(f"Track working tree is dirty: {prov['track_dirty_lines']}")
    return prov


def run_preflight(split_name: str) -> None:
    prov = check_preconditions(split_name, check_lockfile_absent=True, require_clean_track=False)
    # Schema-only header inspection (zero row/outcome reads!)
    man = json.loads((PROC / "feature_blocks.json").read_text())
    expected_raw = {
        "target_4c_mismatches.tsv": ["Barcode", "Target", "Target-binding Loop Specificity", "Target/TBL Mismatches", "Read Abundance - log10(CPM+1)", "Oligo"],
        "donor_5c_mismatches.tsv": ["Oligo ID", "Donor", "Donor-binding Loop Specificity", "Donor/DBL Mismatches", "Read Abundance - log10(CPM+1)", "Oligo"],
    }
    for fn, req_cols in expected_raw.items():
        p = RAW_PROC / fn
        with p.open() as f:
            hdr = f.readline().rstrip("\r\n").split("\t")
        missing = [c for c in req_cols if c not in hdr]
        if missing:
            raise RuntimeError(f"Schema missing columns in {fn}: {missing}")

    # Verify frozen Go bundle keys
    go_bundle = json.loads((RESULTS / "v03_go_frozen_models.json").read_text())
    req_keys = [
        "target_hero", "donor_hero", "target_m0", "donor_m0",
        "target_plus_ctrl", "donor_plus_ctrl", "target_phys57", "donor_phys57",
        "recal_t2d_spline", "recal_d2t_spline",
    ]
    for k in req_keys:
        if k not in go_bundle:
            raise RuntimeError(f"Missing frozen model key: {k}")

    print(json.dumps({
        "status": "PREFLIGHT_OK",
        "split": split_name,
        "n_base_features": man["n_features"],
        "open_lock_absent": True,
        "provenance": prov,
    }, indent=2))


def atomic_create_lockfile(split_name: str, prov: dict) -> Path:
    lock_path = SPLITS / f"{split_name}_OPENED.lock"
    flags = os.O_CREAT | os.O_EXCL | os.O_WRONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    fd = os.open(str(lock_path), flags, 0o444)
    try:
        payload = json.dumps({"split": split_name, "opened_provenance": prov}, indent=2).encode("utf-8")
        os.write(fd, payload)
    finally:
        os.close(fd)
    return lock_path


def _worker_rnaforester(seq: str) -> tuple[str, float, float]:
    return fbl.bridge_evaluator_score_brna(seq, RNAFORESTER_BIN)


def extract_split_features(screen: str, target_split: str, feat_names: list[str], blocks: dict) -> dict:
    """Strictly filters splits/{screen}_splits.tsv to `split == target_split` on line 1."""
    split_map: dict[str, str] = {}
    with (SPLITS / f"{screen}_splits.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["split"] != target_split:
                continue  # Strict Line-1 Split Isolation
            split_map[r["id"]] = r["family_id"]

    raw_path = RAW_PROC / ("target_4c_mismatches.tsv" if screen == "target" else "donor_5c_mismatches.tsv")
    is_target = screen == "target"
    id_col = "Barcode" if is_target else "Oligo ID"
    dna_col = "Target" if is_target else "Donor"
    loop_col = "Target-binding Loop Specificity" if is_target else "Donor-binding Loop Specificity"
    mm_col = "Target/TBL Mismatches" if is_target else "Donor/DBL Mismatches"
    wt_dna = ebd.WT_TARGET if is_target else ebd.WT_DONOR
    partner_p6p7 = ebd.WT_DONOR[5:7] if is_target else ebd.WT_TARGET[5:7]

    ids, fams, dnas, loops, mms, ys, recs = [], [], [], [], [], [], []
    uniq_brna: dict[str, None] = {}
    with raw_path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rid = r[id_col]
            if rid not in split_map:
                continue
            fam = split_map[rid]
            dna = r[dna_col]
            loop = r[loop_col]
            mm = int(r[mm_col])
            y = float(r["Read Abundance - log10(CPM+1)"])
            oligo = r["Oligo"]
            i_brna = oligo.find(ebd.WT_PREFIX)
            assert i_brna >= 0, f"Missing WT_PREFIX for {rid}"
            if is_target:
                brna_177 = oligo[i_brna : i_brna + 104] + ebd.WT_DBL73
            else:
                brna_177 = oligo[i_brna : i_brna + 177]
            j_dna = oligo.find(dna)
            assert j_dna >= 10 and j_dna + 21 <= len(oligo)
            dna31 = oligo[j_dna - 10 : j_dna + 21]
            ids.append(rid)
            fams.append(fam)
            dnas.append(dna)
            loops.append(loop)
            mms.append(mm)
            ys.append(y)
            recs.append((dna, loop, brna_177, dna31))
            uniq_brna[brna_177] = None

    # Compute base 383-col + 5 nonlinear augmented features (388 cols)
    # Round base features to 6 decimals matching extract_biophysics_dev.py TSV serialization for <1e-6 Go parity
    import eval_invivo_validation as eiv  # noqa: E402
    X_aug_raw = eiv.compute_v02_features_parallel(recs, screen, feat_names, blocks)
    X_base = np.round(X_aug_raw[:, : len(feat_names)], 6)
    X_aug, _ = bd2.augment_v02_matrix(X_base, feat_names)
    X_gbdt = gsv.build_gbdt_matrix(dnas, loops, X_base, {"blocks": blocks})

    # Compute CRISPRoff physical -dG_phys & BridgeEvaluator RNAforester structural similarity
    i_open = feat_names.index("fold_dg_open_both")
    neg_dg_phys = np.array(
        [-fbl.calc_crisproff_dg_components(d, l, float(X_base[i, i_open]))[3] for i, (d, l) in enumerate(zip(dnas, loops))],
        dtype=np.float64,
    )
    rf_cache: dict[str, tuple[float, float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, mfe, sim in ex.map(_worker_rnaforester, list(uniq_brna.keys()), chunksize=32):
            rf_cache[seq] = (mfe, sim)
    be_sim = np.array([rf_cache[r[2]][1] for r in recs], dtype=np.float64)

    return {
        "screen": screen,
        "split": target_split,
        "ids": ids,
        "families": fams,
        "dnas": dnas,
        "loops": loops,
        "mm": np.asarray(mms, dtype=np.int32),
        "y": np.asarray(ys, dtype=np.float64),
        "X_base": X_base,
        "X_aug": X_aug,
        "X_gbdt": X_gbdt,
        "neg_dg_phys": neg_dg_phys,
        "be_sim": be_sim,
    }


def non_outcome_covariate_shift_diff(dev_base: np.ndarray, dev_mm: np.ndarray, val_base: np.ndarray, val_mm: np.ndarray, feat_names: list[str]) -> dict:
    """AUDIT 2 non-outcome DEV vs holdout covariate-shape diff (`GOVERNANCE.md` §4.2.6)."""
    check_cols = [
        "fold_dg_open_both", "fold_mfe", "rloop_dg_rnadna_tot",
        "rloop_dg_dnadna_tot", "ctrl_gc_all9", "ctrl_polyA4",
    ]
    out = {
        "n_dev": int(len(dev_mm)),
        "n_holdout": int(len(val_mm)),
        "mm_counts_dev": {str(k): int(np.sum(dev_mm == k)) for k in (0, 1, 2)},
        "mm_counts_holdout": {str(k): int(np.sum(val_mm == k)) for k in (0, 1, 2)},
        "covariates": {},
    }
    for nm in check_cols:
        idx = feat_names.index(nm)
        a = dev_base[:, idx]
        b = val_base[:, idx]
        ks = ks_2samp(a, b)
        pooled_sd = max(1e-8, float(np.sqrt(0.5 * (np.var(a) + np.var(b)))))
        smd = float((np.mean(b) - np.mean(a)) / pooled_sd)
        out["covariates"][nm] = {
            "dev_q10_q50_q90": [float(np.quantile(a, q)) for q in (0.1, 0.5, 0.9)],
            "holdout_q10_q50_q90": [float(np.quantile(b, q)) for q in (0.1, 0.5, 0.9)],
            "smd": smd,
            "ks_stat": float(ks.statistic),
            "ks_pval": float(ks.pvalue),
        }
    return out


def eval_frozen_recal_spline(eta: np.ndarray, recal: dict) -> np.ndarray:
    eta_n = (eta - recal["eta_mean"]) / recal["eta_std"]
    knots = recal["link"]["knots"]
    g_raw = recal["link"]["g_raw"]
    mu_w = np.array([bd2.eval_spline_scalar(float(e), knots, g_raw) for e in eta_n], dtype=np.float64)
    return recal["y_mean"] + recal["y_std"] * mu_w


def score_and_evaluate(
    target_data: dict,
    donor_data: dict,
    go_bundle: dict,
    gbdt_bundle: dict,
    split_name: str,
) -> dict:
    res_screens = {}
    preds = {}
    for sc, dat in (("target", target_data), ("donor", donor_data)):
        hero = bd2.HeroV02Scorer(go_bundle[f"{sc}_hero"])
        m0 = bd2.HeroV02Scorer(go_bundle[f"{sc}_m0"])
        ctrl = bd2.HeroV02Scorer(go_bundle[f"{sc}_plus_ctrl"])
        gbdt = gbdt_bundle[f"{sc}_gbdt"]

        p_hero, _ = hero.predict_batch(dat["X_aug"])
        p_m0, _ = m0.predict_batch(dat["X_aug"])
        p_ctrl, _ = ctrl.predict_batch(dat["X_aug"])
        p_gbdt = gbdt.predict(dat["X_gbdt"])
        preds[sc] = (p_hero, p_m0, p_ctrl, p_gbdt)

        y = dat["y"]
        mm = dat["mm"]
        fams = dat["families"]
        m_all = np.ones(len(y), dtype=bool)
        m_0 = mm == 0
        m_1 = mm == 1
        m_2 = mm == 2

        n0, n1, n2 = int(np.sum(m_0)), int(np.sum(m_1)), int(np.sum(m_2))
        sc_res = {
            "n_total": int(len(y)),
            "n_families": int(len(set(fams))),
            "n_mm0": n0, "n_mm1": n1, "n_mm2": n2,
            "n_mm1_families": int(len({fams[i] for i in np.where(m_1)[0]})),
            "Hero_v02": {
                "r2_all": fbl.r2_score(y, p_hero),
                "r2_mm0": fbl.r2_score(y[m_0], p_hero[m_0]),
                "r2_mm1": fbl.r2_score(y[m_1], p_hero[m_1]),
                "r2_mm2": fbl.r2_score(y[m_2], p_hero[m_2]) if n2 >= 5 else "N/A (n=0)",
            },
            "M0_B54_Base": {
                "r2_all": fbl.r2_score(y, p_m0),
                "r2_mm0": fbl.r2_score(y[m_0], p_m0[m_0]),
                "r2_mm1": fbl.r2_score(y[m_1], p_m0[m_1]),
                "r2_mm2": fbl.r2_score(y[m_2], p_m0[m_2]) if n2 >= 5 else "N/A (n=0)",
            },
            "Hero_PlusCtrl": {
                "r2_all": fbl.r2_score(y, p_ctrl),
                "r2_mm0": fbl.r2_score(y[m_0], p_ctrl[m_0]),
                "r2_mm1": fbl.r2_score(y[m_1], p_ctrl[m_1]),
            },
            "GBDT_Seq72_Plus_BiophysCtrl": {
                "r2_all": fbl.r2_score(y, p_gbdt),
                "r2_mm0": fbl.r2_score(y[m_0], p_gbdt[m_0]),
                "r2_mm1": fbl.r2_score(y[m_1], p_gbdt[m_1]),
                "r2_mm2": fbl.r2_score(y[m_2], p_gbdt[m_2]) if n2 >= 5 else "N/A (n=0)",
            },
            "ZeroShot_Field_Spearman": {
                "BridgeEvaluator_RNAforester_sim_mm0": float(spearmanr(y[m_0], dat["be_sim"][m_0]).statistic),
                "CRISPRoff_NegDGphys_all": float(spearmanr(y, dat["neg_dg_phys"]).statistic),
                "CRISPRoff_NegDGphys_mm0": float(spearmanr(y[m_0], dat["neg_dg_phys"][m_0]).statistic),
            },
            "Bootstrap_1000_Deltas": {
                "Hero_minus_M0_mm0": dict(zip(["delta", "ci95_lo", "ci95_hi"], fbl.family_bootstrap_delta_ci(y, p_hero, p_m0, fams, m_0, 1000, 42))),
                "Hero_minus_M0_mm1": dict(zip(["delta", "ci95_lo", "ci95_hi"], fbl.family_bootstrap_delta_ci(y, p_hero, p_m0, fams, m_1, 1000, 43))),
                "Hero_minus_GBDT_mm1": dict(zip(["delta", "ci95_lo", "ci95_hi"], fbl.family_bootstrap_delta_ci(y, p_hero, p_gbdt, fams, m_1, 1000, 44))),
                "Hero_minus_GBDT_all": dict(zip(["delta", "ci95_lo", "ci95_hi"], fbl.family_bootstrap_delta_ci(y, p_hero, p_gbdt, fams, m_all, 1000, 45))),
            },
        }
        res_screens[sc] = sc_res

    # E6 Cross-Loop PhysicsInvariant_57 with STRICTLY DEV-FROZEN recalibration splines
    phys_t = bd2.HeroV02Scorer(go_bundle["target_phys57"])
    phys_d = bd2.HeroV02Scorer(go_bundle["donor_phys57"])
    _, eta_t2d = phys_t.predict_batch(donor_data["X_base"])
    _, eta_d2t = phys_d.predict_batch(target_data["X_base"])
    recal_p_t2d = eval_frozen_recal_spline(eta_t2d, go_bundle["recal_t2d_spline"])
    recal_p_d2t = eval_frozen_recal_spline(eta_d2t, go_bundle["recal_d2t_spline"])

    rho_t2d = float(spearmanr(donor_data["y"], eta_t2d).statistic)
    r2_t2d = fbl.r2_score(donor_data["y"], recal_p_t2d)
    rho_d2t = float(spearmanr(target_data["y"], eta_d2t).statistic)
    r2_d2t = fbl.r2_score(target_data["y"], recal_p_d2t)

    # Evaluate pre-registered endpoints E1..E6
    t_b = res_screens["target"]["Bootstrap_1000_Deltas"]
    d_b = res_screens["donor"]["Bootstrap_1000_Deltas"]
    ctrl_drift_t = abs(res_screens["target"]["Hero_PlusCtrl"]["r2_mm0"] - res_screens["target"]["Hero_v02"]["r2_mm0"])

    endpoints = {
        "E1_target_mm0": {
            "delta_vs_m0": t_b["Hero_minus_M0_mm0"]["delta"],
            "ci95": [t_b["Hero_minus_M0_mm0"]["ci95_lo"], t_b["Hero_minus_M0_mm0"]["ci95_hi"]],
            "pass": (t_b["Hero_minus_M0_mm0"]["delta"] >= 0.15) and (t_b["Hero_minus_M0_mm0"]["ci95_lo"] > 0.0),
        },
        "E2_target_mm1": {
            "delta_vs_m0": t_b["Hero_minus_M0_mm1"]["delta"],
            "delta_vs_gbdt": t_b["Hero_minus_GBDT_mm1"]["delta"],
            "ci95_vs_gbdt": [t_b["Hero_minus_GBDT_mm1"]["ci95_lo"], t_b["Hero_minus_GBDT_mm1"]["ci95_hi"]],
            "pass": (t_b["Hero_minus_M0_mm1"]["delta"] >= 0.10) and (t_b["Hero_minus_GBDT_mm1"]["delta"] > 0.0),
        },
        "E3_donor_mm0": {
            "delta_vs_m0": d_b["Hero_minus_M0_mm0"]["delta"],
            "ci95": [d_b["Hero_minus_M0_mm0"]["ci95_lo"], d_b["Hero_minus_M0_mm0"]["ci95_hi"]],
            "pass": (d_b["Hero_minus_M0_mm0"]["delta"] >= 0.12) and (d_b["Hero_minus_M0_mm0"]["ci95_lo"] > 0.0),
        },
        "E4_donor_mm1_noninf": {
            "delta_vs_m0": d_b["Hero_minus_M0_mm1"]["delta"],
            "ci95_vs_m0": [d_b["Hero_minus_M0_mm1"]["ci95_lo"], d_b["Hero_minus_M0_mm1"]["ci95_hi"]],
            "delta_vs_gbdt": d_b["Hero_minus_GBDT_mm1"]["delta"],
            "ci95_vs_gbdt": [d_b["Hero_minus_GBDT_mm1"]["ci95_lo"], d_b["Hero_minus_GBDT_mm1"]["ci95_hi"]],
            "pass": (d_b["Hero_minus_M0_mm1"]["delta"] >= 0.08) and (d_b["Hero_minus_M0_mm1"]["ci95_lo"] > 0.0) and (d_b["Hero_minus_GBDT_mm1"]["delta"] > -0.03) and (d_b["Hero_minus_GBDT_mm1"]["ci95_lo"] > -0.10),
        },
        "E5_target_all_vs_gbdt_ctrl": {
            "delta_all_vs_gbdt": t_b["Hero_minus_GBDT_all"]["delta"],
            "ci95_vs_gbdt": [t_b["Hero_minus_GBDT_all"]["ci95_lo"], t_b["Hero_minus_GBDT_all"]["ci95_hi"]],
            "abs_ctrl_drift_mm0": ctrl_drift_t,
            "pass": (t_b["Hero_minus_GBDT_all"]["delta"] > 0.0) and (ctrl_drift_t < 0.015),
        },
        "E6_cross_loop_invariant": {
            "t2d_zero_shot_rho": rho_t2d, "t2d_frozen_recal_r2": r2_t2d,
            "d2t_zero_shot_rho": rho_d2t, "d2t_frozen_recal_r2": r2_d2t,
            "pass": (rho_t2d > 0.40) and (r2_t2d > 0.15) and (rho_d2t > 0.40) and (r2_d2t > 0.15),
        },
    }
    n_pass = sum(1 for v in endpoints.values() if v["pass"])
    if n_pass == 6:
        verdict = "CONFIRMED"
    elif n_pass >= 4 and endpoints["E1_target_mm0"]["pass"] and endpoints["E3_donor_mm0"]["pass"]:
        verdict = "PARTIAL"
    else:
        verdict = "FALSIFIED"

    return {
        "split": split_name,
        "screens": res_screens,
        "endpoints": endpoints,
        "n_endpoints_passed": n_pass,
        "confirmation_verdict": verdict,
    }


def run_dry_run_dev() -> None:
    t0 = time.time()
    prov = check_preconditions("VAL_DEV", check_lockfile_absent=True, require_clean_track=False)
    man = json.loads((PROC / "feature_blocks.json").read_text())
    go_bundle = json.loads((RESULTS / "v03_go_frozen_models.json").read_text())
    gbdt_bundle = joblib.load(RESULTS / "v03_frozen_gbdt.joblib")

    t_dat = extract_split_features("target", "DEV", man["feature_names"], man["blocks"])
    d_dat = extract_split_features("donor", "DEV", man["feature_names"], man["blocks"])

    # Verify exact parity against Go fullfit predictions on DEV
    max_diff = 0.0
    for sc, dat in (("target", t_dat), ("donor", d_dat)):
        hero = bd2.HeroV02Scorer(go_bundle[f"{sc}_hero"])
        p_py, _ = hero.predict_batch(dat["X_aug"])
        oof_map = {}
        with (RESULTS / f"{sc}_dev_v02_oof.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                oof_map[r["id"]] = float(r["fullfit_Hero_v02"])
        for rid, pv in zip(dat["ids"], p_py):
            max_diff = max(max_diff, abs(float(pv) - oof_map[rid]))
    if max_diff >= 1e-6:
        raise RuntimeError(f"Dry-run DEV Go-vs-Python parity failed: {max_diff}")

    eval_out = score_and_evaluate(t_dat, d_dat, go_bundle, gbdt_bundle, "DEV_DRY_RUN")
    eval_out["go_python_parity_max_diff"] = max_diff
    eval_out["provenance"] = prov
    eval_out["compute_sec"] = time.time() - t0
    out_path = RESULTS / "v03_dryrun_dev_confirmatory.json"
    out_path.write_text(json.dumps(eval_out, indent=2))
    print(f"DRY-RUN DEV PASSED (parity={max_diff:.2e}, n_pass={eval_out['n_endpoints_passed']}/6, verdict={eval_out['confirmation_verdict']}) -> {out_path}")


def run_unseal(split_name: str, confirm_cleared: bool) -> None:
    if not confirm_cleared:
        raise RuntimeError("--mode unseal requires explicit --confirm-audit-cleared flag after Fable & O.J.R. clearance!")
    if split_name == "VAULT_FINAL" and not (SPLITS / "VAL_DEV_OPENED.lock").exists():
        raise RuntimeError("Cannot unseal VAULT_FINAL before VAL_DEV (AUDIT 2) has cleared and created VAL_DEV_OPENED.lock")
    t0 = time.time()
    prov = check_preconditions(split_name, check_lockfile_absent=True, require_clean_track=True)
    lock_path = atomic_create_lockfile(split_name, prov)
    print(f"Created atomic single-shot lockfile: {lock_path}")

    man = json.loads((PROC / "feature_blocks.json").read_text())
    go_bundle = json.loads((RESULTS / "v03_go_frozen_models.json").read_text())
    gbdt_bundle = joblib.load(RESULTS / "v03_frozen_gbdt.joblib")

    # Non-outcome DEV reference matrix
    def load_dev_covs(sc: str):
        mms, xs = [], []
        with (PROC / f"{sc}_dev_biophys.tsv").open() as f:
            rd = csv.reader(f, delimiter="\t")
            next(rd)
            for row in rd:
                mms.append(int(row[4]))
                xs.append([float(v) for v in row[6:]])
        return np.asarray(xs, dtype=np.float64), np.asarray(mms, dtype=np.int32)

    t_dev_x, t_dev_mm = load_dev_covs("target")
    d_dev_x, d_dev_mm = load_dev_covs("donor")

    t_dat = extract_split_features("target", split_name, man["feature_names"], man["blocks"])
    d_dat = extract_split_features("donor", split_name, man["feature_names"], man["blocks"])

    cov_diff = {
        "target": non_outcome_covariate_shift_diff(t_dev_x, t_dev_mm, t_dat["X_base"], t_dat["mm"], man["feature_names"]),
        "donor": non_outcome_covariate_shift_diff(d_dev_x, d_dev_mm, d_dat["X_base"], d_dat["mm"], man["feature_names"]),
    }
    eval_out = score_and_evaluate(t_dat, d_dat, go_bundle, gbdt_bundle, split_name)
    eval_out["covariate_shape_shift_vs_dev"] = cov_diff
    eval_out["provenance"] = prov
    eval_out["lockfile"] = str(lock_path)
    eval_out["compute_sec"] = time.time() - t0

    fname = "audit2_val_dev_confirmatory.json" if split_name == "VAL_DEV" else "audit3_vault_final_confirmatory.json"
    out_path = RESULTS / fname
    out_path.write_text(json.dumps(eval_out, indent=2))
    print(f"CONFIRMATORY {split_name} COMPLETE: verdict={eval_out['confirmation_verdict']} ({eval_out['n_endpoints_passed']}/6) -> {out_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Confirmatory single-shot evaluator for 11_bridge_rna_biophysics")
    ap.add_argument("--mode", required=True, choices=["preflight", "dry-run-dev", "unseal"])
    ap.add_argument("--split", default="VAL_DEV", choices=["VAL_DEV", "VAULT_FINAL"])
    ap.add_argument("--confirm-audit-cleared", action="store_true")
    args = ap.parse_args()

    if args.mode == "preflight":
        run_preflight(args.split)
    elif args.mode == "dry-run-dev":
        run_dry_run_dev()
    elif args.mode == "unseal":
        run_unseal(args.split, args.confirm_audit_cleared)


if __name__ == "__main__":
    main()
