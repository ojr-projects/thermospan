#!/usr/bin/env python3
"""DEV-only GBDT Nonlinear Ceiling Check on exact same 10 family-disjoint folds.

Evaluates sklearn HistGradientBoostingRegressor on:
  1. B_54 alone
  2. B_54 + All Biophysics (F_FOLD + F_RLOOP + F_HSG + F_MM16)
  3. Raw 11-bp (DNA, Loop) one-hot + All Biophysics + F_CTRL
Strict Line-1 Vault Guard: asserts splits/.vault_locked exists and verifies all rows are DEV.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
PROC = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
DNA_BASES = ("A", "C", "G", "T")
PROG_POS = [0, 1, 2, 3, 4, 5, 6, 9, 10]


def assert_vault_locked() -> None:
    if not (WS / "splits" / ".vault_locked").exists():
        raise RuntimeError("Missing splits/.vault_locked")


def fold_of_family(fam: str, n_folds: int = 10) -> int:
    h = hashlib.sha256(fam.encode()).digest()
    v = (h[0] << 24) | (h[1] << 16) | (h[2] << 8) | h[3]
    return v % n_folds


def r2_score(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    sst = float(np.sum((y_true - np.mean(y_true)) ** 2))
    if sst <= 1e-30:
        return 0.0
    sse = float(np.sum((y_true - y_pred) ** 2))
    return 1.0 - sse / sst


def load_dev_allowed(split_tsv: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    with split_tsv.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["split"] != "DEV":
                continue  # Strict Line-1 Vault Guard
            out[r["id"]] = r["family_id"]
    return out


def eval_screen(screen: str, tsv_path: Path, split_path: Path, manifest: dict) -> list[dict]:
    allowed = load_dev_allowed(split_path)
    fams, mms, ys, xs, dnas, loops = [], [], [], [], [], []
    with tsv_path.open() as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        nf = manifest["n_features"]
        assert len(hdr) == 6 + nf
        for row in rd:
            rid, fam = row[0], row[1]
            if rid not in allowed or allowed[rid] != fam:
                raise RuntimeError(f"Vault violation: {rid}")
            dnas.append(row[2])
            loops.append(row[3])
            mms.append(int(row[4]))
            ys.append(float(row[5]))
            fams.append(fam)
            xs.append([float(v) for v in row[6:]])

    X_all = np.asarray(xs, dtype=np.float32)
    y = np.asarray(ys, dtype=np.float64)
    mm = np.asarray(mms, dtype=np.int32)
    folds = np.asarray([fold_of_family(fam, 10) for fam in fams], dtype=np.int32)

    # Build raw sequence one-hot (DNA 9*4 + Loop 9*4 = 72)
    n = len(dnas)
    X_seq = np.zeros((n, 72), dtype=np.float32)
    bmap = {"A": 0, "C": 1, "G": 2, "T": 3}
    for i, (d, l) in enumerate(zip(dnas, loops)):
        for g, pos in enumerate(PROG_POS):
            X_seq[i, g * 4 + bmap[d[pos]]] = 1.0
            X_seq[i, 36 + g * 4 + bmap[l[pos]]] = 1.0

    blocks = manifest["blocks"]
    cols_b54 = blocks["B_54"]
    cols_m6 = blocks["B_54"] + blocks["F_FOLD"] + blocks["F_RLOOP"] + blocks["F_HSG"] + blocks["F_MM16"]
    cols_m6_ctrl = cols_m6 + blocks["F_CTRL"]

    configs = [
        ("GBDT_B54", X_all[:, cols_b54]),
        ("GBDT_M6_Biophys", X_all[:, cols_m6]),
        ("GBDT_Seq72_Plus_BiophysCtrl", np.hstack([X_seq, X_all[:, cols_m6_ctrl]])),
    ]

    results = []
    for name, Xmat in configs:
        t0 = time.time()
        oof = np.zeros(n, dtype=np.float64)
        for fold in range(10):
            te = folds == fold
            tr = ~te
            reg = HistGradientBoostingRegressor(
                max_iter=350,
                learning_rate=0.04,
                max_leaf_nodes=31,
                min_samples_leaf=25,
                l2_regularization=1.0,
                early_stopping=True,
                validation_fraction=0.1,
                n_iter_no_change=20,
                random_state=42 + fold,
            )
            reg.fit(Xmat[tr], y[tr])
            oof[te] = reg.predict(Xmat[te])
        m0 = mm == 0
        m1 = mm == 1
        m2 = mm == 2
        res = {
            "model": name,
            "screen": screen,
            "n_cols": int(Xmat.shape[1]),
            "r2_all": r2_score(y, oof),
            "spearman_all": float(spearmanr(y, oof).statistic),
            "r2_mm0": r2_score(y[m0], oof[m0]),
            "spearman_mm0": float(spearmanr(y[m0], oof[m0]).statistic),
            "r2_mm1": r2_score(y[m1], oof[m1]),
            "spearman_mm1": float(spearmanr(y[m1], oof[m1]).statistic),
            "r2_mm2": r2_score(y[m2], oof[m2]) if np.sum(m2) > 5 else 0.0,
            "sec": time.time() - t0,
        }
        results.append(res)
        print(
            f"[{screen}] {name:30s} | all={res['r2_all']:.4f} | mm0={res['r2_mm0']:.4f} "
            f"| mm1={res['r2_mm1']:.4f} | mm2={res['r2_mm2']:.4f} ({res['sec']:.1f}s)"
        )
    return results


def main() -> None:
    assert_vault_locked()
    manifest = json.loads((PROC / "feature_blocks.json").read_text())
    out = {
        "target_gbdt": eval_screen("target", PROC / "target_dev_biophys.tsv", WS / "splits" / "target_splits.tsv", manifest),
        "donor_gbdt": eval_screen("donor", PROC / "donor_dev_biophys.tsv", WS / "splits" / "donor_splits.tsv", manifest),
    }
    (WS / "results" / "v005_gbdt_ceiling.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
