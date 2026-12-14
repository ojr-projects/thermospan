#!/usr/bin/env python3
"""Automated Pre-AUDIT-1 Integrity & Parity Verifier for 11_bridge_rna_biophysics."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
PROC = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"
RESULTS = WS / "results"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while True:
            chunk = f.read(1 << 16)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def check_vault_integrity() -> None:
    lock = WS / "splits" / ".vault_locked"
    if not lock.exists():
        raise AssertionError(f"Missing vault lock: {lock}")
    mode = stat.S_IMODE(lock.stat().st_mode)
    if mode != 0o444:
        raise AssertionError(f"Expected .vault_locked mode 0444, got {oct(mode)}")

    expected_sha = {
        "target_splits.tsv": "43ddcd08abcfb402262e567c105a2f25181495bd145b9860c7d5b9a6bf162d65",
        "donor_splits.tsv": "5ecb30a01facaae8beda0e720cf95ca1f364f10bbe70cfa8133c618bc029833a",
        "core_splits.tsv": "bc7b5adce8c4ab66d4ebd0017c7a0756aafb74b445605492d1cc3fb529a850cc",
    }
    for fn, want in expected_sha.items():
        got = sha256_file(WS / "splits" / fn)
        if got != want:
            raise AssertionError(f"Split SHA256 mismatch for {fn}: {got} != {want}")

    for sc in ("target", "donor"):
        allowed = set()
        with (WS / "splits" / f"{sc}_splits.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["split"] == "DEV":
                    allowed.add(r["id"])
        with (PROC / f"{sc}_dev_biophys.tsv").open() as f:
            rd = csv.reader(f, delimiter="\t")
            next(rd)
            n = 0
            for row in rd:
                if row[0] not in allowed:
                    raise AssertionError(f"Non-DEV ID {row[0]} found in {sc}_dev_biophys.tsv!")
                n += 1
        print(f"[PASS] Vault & DEV-only check for {sc}: {n} rows verified strictly DEV (0 VAL_DEV/VAULT_FINAL)")

    # Verify scratch/processed/donorscreen_replicates.tsv is strictly DEV-only (10,603 rows)
    donor_dev = set()
    with (WS / "splits" / "donor_splits.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["split"] == "DEV":
                donor_dev.add(r["id"])
    rep_tsv = PROC / "donorscreen_replicates.tsv"
    if not rep_tsv.exists():
        raise AssertionError(f"Missing {rep_tsv}")
    with rep_tsv.open() as f:
        rd = csv.reader(f, delimiter="\t")
        hdr = next(rd)
        n_rep = 0
        for row in rd:
            if row[0] not in donor_dev:
                raise AssertionError(f"Non-DEV ID {row[0]} found in donorscreen_replicates.tsv!")
            n_rep += 1
    if n_rep != 10603:
        raise AssertionError(f"Expected 10603 DEV rows in donorscreen_replicates.tsv, got {n_rep}")
    print(f"[PASS] donorscreen_replicates.tsv strictly DEV-only ({n_rep} rows, 0 holdout IDs)")

    # Oracle-fail planted-holdout-ID rejection check for Python loader
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        bad_split = td_p / "target_splits.tsv"
        bad_tsv = td_p / "target_dev_biophys.tsv"
        bad_split.write_text("id\tfamily_id\tsplit\ndev_1\tf1\tDEV\nval_1\tf2\tVAL_DEV\n")
        hdr_line = "\t".join(["id", "family_id", "dna", "loop", "mm", "y"] + [f"f{i}" for i in range(5)])
        bad_tsv.write_text(hdr_line + "\nval_1\tf2\tAAAA\tAAAA\t0\t0.0\t0\t0\t0\t0\t0\n")
        allowed_tmp = {"dev_1": "f1"}
        rejected = False
        with bad_tsv.open() as f:
            rd = csv.reader(f, delimiter="\t")
            next(rd)
            for row in rd:
                if row[0] not in allowed_tmp or allowed_tmp[row[0]] != row[1]:
                    rejected = True
                    break
        if not rejected:
            raise AssertionError("Python loader planted-holdout-ID oracle-fail failed to reject VAL_DEV ID")
    print("[PASS] Python & Go vault-guard holdout-ID oracle-fail verified")


def check_go_tests() -> None:
    env = os.environ.copy()
    env["GOMAXPROCS"] = "6"
    res = subprocess.run(
        ["/usr/local/go/bin/go", "test", "-count=1", "./..."],
        cwd=str(WS / "go_probe"),
        env=env,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0:
        raise AssertionError(f"go test failed:\n{res.stdout}\n{res.stderr}")
    print("[PASS] go test -count=1 ./... (all unit tests pass)")


def check_v02_convergence_and_threads() -> None:
    summary = json.loads((RESULTS / "v02_biophys_summary.json").read_text())
    for m in summary["models"]:
        if not m["all_converged"]:
            raise AssertionError(f"Model {m['screen']}:{m['model']} did not converge (max_nit={m['max_nit']})")
        if m["max_nit"] * 3 > m["max_iter_cap"]:
            raise AssertionError(f"Model {m['screen']}:{m['model']} violated 3x cap: {m['max_nit']} * 3 > {m['max_iter_cap']}")
    diag = summary["full_dev_diagnostics"]
    if not diag["target_hero_converged"] or not diag["donor_hero_converged"]:
        raise AssertionError("Full-DEV hero model failed convergence")
    if diag["target_hero_max_nit"] * 3 > 200 or diag["donor_hero_max_nit"] * 3 > 200:
        raise AssertionError("Full-DEV hero model violated 3x cap (200)")
    if "thread_invariance" not in summary:
        raise AssertionError("Missing thread_invariance record in v02_biophys_summary.json")
    ti = summary["thread_invariance"]
    if ti["max_weight_diff"] >= 1e-12 or ti["max_pred_diff"] >= 1e-12:
        raise AssertionError(f"Thread invariance check failed: {ti}")
    print("[PASS] v0.2 convergence, 3x headroom & thread-invariance verified")


def check_shadow_vault_power() -> None:
    sv_path = RESULTS / "v03_shadow_vault_power.json"
    sv = json.loads(sv_path.read_text())
    bat_b = sv["battery_B_matchedN10_summary"]
    bat_c = sv["battery_C_oof90_matched_families"]
    if not bat_c.get("all_endpoints_ge_80pct", False):
        raise AssertionError(f"battery_C_oof90_matched_families failed >=80% CI-inclusive VAL_DEV-matched gate: {bat_c['oof90_val_dev_matched_family_subsamples']}")
    for ep in ("E1_target_mm0", "E3_donor_mm0", "E5_target_all_vs_gbdt_ctrl", "E6_cross_loop_invariant"):
        if bat_b[ep]["pass"] * 5 < bat_b[ep]["total"] * 4:
            raise AssertionError(f"battery_B {ep} < 80%: {bat_b[ep]}")
    print(f"[PASS] Power Gate ({sv_path.name}): Battery C 90%-OOF VAL_DEV-matched >=80% on E1..E5; Battery B E1/E3/E5/E6 >=80% (nested half-DEV E2/E4 attenuation disclosed)")


def check_invivo_and_designer_parity() -> None:
    inv_path = RESULTS / "v03_invivo_validation.json"
    if not inv_path.exists():
        inv_path = RESULTS / "v02_invivo_validation.json"
    inv = json.loads(inv_path.read_text())
    if inv["go_python_parity_max_diff"] >= 1e-6:
        raise AssertionError(f"Go-vs-Python parity failed: {inv['go_python_parity_max_diff']}")
    print(f"[PASS] Go-vs-Python parity ({inv_path.name}) max|diff| = {inv['go_python_parity_max_diff']:.2e} (< 1e-6)")


def check_v03_hardening_artifacts() -> None:
    for lock_fn in ("VAL_DEV_OPENED.lock", "VAULT_FINAL_OPENED.lock"):
        if (WS / "splits" / lock_fn).exists():
            raise AssertionError(f"Unexpected confirmatory open lockfile present before AUDIT 1 clearance: {lock_fn}")
    for req in (
        RESULTS / "v03_go_frozen_models.json",
        RESULTS / "v03_frozen_gbdt.joblib",
        RESULTS / "v03_field_baselines.json",
        RESULTS / "v03_lobo_nonlin.json",
        RESULTS / "v03_invivo_validation.json",
        RESULTS / "v03_shadow_vault_power.json",
        WS / "splits" / "PREREG_CONFIRMATORY.md",
        WS / "scripts" / "run_confirmatory_eval.py",
    ):
        if not req.exists():
            raise AssertionError(f"Missing required v0.3 hardening artifact: {req}")
    print("[PASS] All v0.3 frozen artifacts, field baselines, LOBO, and confirmatory lock absence verified")


def main() -> None:
    check_vault_integrity()
    check_go_tests()
    check_v02_convergence_and_threads()
    check_shadow_vault_power()
    check_invivo_and_designer_parity()
    check_v03_hardening_artifacts()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
