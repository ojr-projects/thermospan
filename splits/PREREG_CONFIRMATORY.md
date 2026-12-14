# Pre-Registered Confirmatory Protocol (`PREREG_CONFIRMATORY.md`) — `11_bridge_rna_biophysics`

- **Effective Date (UTC):** `2026-12-13` (Pre-`AUDIT 1A` Pass 2 & Strictly Pre-Unseal)
- **Vault Partition:** Inherits verbatim single-salt (`Multicollis-maximalis::cld319_bridge_rna_epistasis::v1`) split tables [`target_splits.tsv`](target_splits.tsv) (`43ddcd08abcfb402262e567c105a2f25181495bd145b9860c7d5b9a6bf162d65`) and [`donor_splits.tsv`](donor_splits.tsv) (`5ecb30a01facaae8beda0e720cf95ca1f364f10bbe70cfa8133c618bc029833a`) under [`SPLIT_PROTOCOL.md`](SPLIT_PROTOCOL.md).
- **Locked Runner & Artifacts:** Evaluated **strictly once per holdout split** (`VAL_DEV` for `AUDIT 2`; `VAULT_FINAL` for `AUDIT 3`) by [`../scripts/run_confirmatory_eval.py`](../scripts/run_confirmatory_eval.py) (`--mode unseal --split <SPLIT> --confirm-audit-cleared`), which enforces atomic single-shot lockfiles (`splits/VAL_DEV_OPENED.lock` and `splits/VAULT_FINAL_OPENED.lock` via `O_CREAT | O_EXCL | O_NOFOLLOW`, mode `0444`) BEFORE ingesting any holdout row.

---

## 1. Explicitly Frozen Confirmatory Models (Fit 100% on `DEV` Only)

All model weights, standardization scalers, spline knots, regularization hyperparameters, deterministic early-stopping tree counts, and cross-loop 1D recalibration splines are serialized strictly from `DEV` (`N_Target = 9,016`, `N_Donor = 10,603`):

1. **Hero Biophysical Model (`M6_HierBlockL2_v02`):** `299`-column (`86` Core + `213` Sparse) Hierarchical Block-L2 Exact-Newton SIM (`target_hero`, `donor_hero` in `results/v03_go_frozen_models.json`).
2. **Sequence Additive Baseline (`M0_B54_Base`):** `54`-column mononucleotide + coarse mismatch SIM (`target_m0`, `donor_m0` in `results/v03_go_frozen_models.json`).
3. **Negative-Control Drift Probe (`Hero_PlusCtrl`):** `311`-column SIM (`M6` + `12` GC/homopolymer/WT-Hamming/promoter sequence controls: `target_plus_ctrl`, `donor_plus_ctrl`).
4. **Black-Box Tree Baseline (`GBDT_Seq72_Plus_BiophysCtrl`):** `455`-column `HistGradientBoostingRegressor` (`72` one-hot sequence + `383` biophysical/control features) with deterministic family-grouped early stopping (`results/v03_frozen_gbdt.joblib`).
5. **Cross-Loop Invariant Transfer (`PhysicsInvariant_57` + `DEV`-Frozen Recalibration Splines):** `57` non-positional biophysical features (`target_phys57`, `donor_phys57`) paired with **strictly `DEV`-fitted** 1D cubic-spline recalibration maps (`recal_t2d_spline` fit on `Donor_DEV`; `recal_d2t_spline` fit on `Target_DEV`) — **zero holdout refitting allowed**.
6. **External Field Comparators (`AUDIT 1B` `[T11-D1]`, `[T11-D2a]`):** Zero-shot `BridgeEvaluator` v1.0.0 structural similarity (`RNA.fold` + `RNAforester -r --score` vs. native `177`-nt `IS621`) and `CRISPRoff`-adapted physical free energy ($-\Delta G_{\text{phys}}$, `Sugimoto 1995/2000` + `Watkins 2011` + `SantaLucia 2004` + `ViennaRNA` $\Delta G_{\text{open}}$).

---

## 2. Pre-Registered Primary Endpoints (`E1`–`E6`) & Family-Clustered Bootstrap Protocol

All uncertainty intervals use **`B = 1,000` sequence-family-clustered bootstrap resamples** (`seed = 42..45`, sampling `family_id` clusters with replacement) on the held-out split (`VAL_DEV` or `VAULT_FINAL`):

| Endpoint | Screen / Stratum | Quantitative Pass Criterion | Rationale & Calibration (`[T11-S2]`) |
|---|---|---|---|
| **`E1`** | **Target `mm = 0`** | $\Delta R^2(\text{Hero} - M_0) \ge +0.15$ **AND** `95%` family CI lower bound $> 0$ | Primary matched-guide efficiency uplift over mononucleotides |
| **`E2`** | **Target `mm = 1`** | $\Delta R^2(\text{Hero} - M_0) \ge +0.10$ **AND** $\Delta R^2(\text{Hero} - \text{GBDT}) > 0$ | Strict GBDT superiority on mismatch survival (`~270` `VAL_DEV` / `~265` `VAULT_FINAL` families) |
| **`E3`** | **Donor `mm = 0`** | $\Delta R^2(\text{Hero} - M_0) \ge +0.12$ **AND** `95%` family CI lower bound $> 0$ | Second-loop generalization (`~1,285` `VAL_DEV` / `~1,332` `VAULT_FINAL` families) |
| **`E4`** | **Donor `mm = 1`** | $\Delta R^2(\text{Hero} - M_0) \ge +0.08$ (`95%` family CI $> 0$) **AND** non-inferiority vs. `GBDT` ($\Delta R^2(\text{Hero} - \text{GBDT}) > -0.03$ **AND** `95%` family CI lower bound $> -0.10$) | Donor `mm = 1` oligos occupy only `52` `DEV` / `~21` `VAL_DEV` / `~29` `VAULT_FINAL` saturation families (`[T11-S2]`; `SE ≈ 1.57×` larger on `21` clusters) |
| **`E5`** | **Target `all` & Control Stability** | $\Delta R^2(\text{Hero} - \text{GBDT})_{\text{all}} > 0$ **AND** $\|\Delta R^2(\text{PlusCtrl} - \text{Hero})_{\text{mm}=0}\| < 0.015$ | Absorbs zero-floor censoring (`mm=1/2`) cleanly + rules out composition/promoter confounder drift |
| **`E6`** | **Cross-Loop Invariant (`PhysicsInvariant_57`)** | Zero-shot Spearman $\rho > 0.40$ **AND** `DEV`-frozen recalibrated $R^2 > 0.15$ in **both** `Target -> Donor` and `Donor -> Target` | Proves assay-invariant latent biophysical mechanics without refitting links on holdout data |

---

## 3. Structural Exclusions, Zero-Sample Handling & Final Decision Rule (`[T11-S1c]`)

1. **`Donor VAL_DEV mm = 2` Structural Exclusion (`N/A (n = 0)`):** Under the inherited `cld319` single-salt partition (`SPLIT_PROTOCOL.md` §2), Donor `Fig. 5C` contains `4` `mm = 2` clusters (`1` in `DEV` [`n = 432`], **`0` in `VAL_DEV` [`n = 0`]**, and `3` in `VAULT_FINAL` [`n = 648`]). Therefore `Donor VAL_DEV R²_mm2` is pre-registered as structural **`N/A (n = 0)`**; Donor `mm = 2` zero-floor stability (`Hero` vs. `GBDT`) is evaluated definitively at `AUDIT 3` (`VAULT_FINAL`, `n = 648`).
2. **`core_splits.tsv` (`Fig. 4B` Core Mutants) Out-of-Scope:** `core_splits.tsv` (`350 VAL_DEV` / `525 VAULT_FINAL`) encodes `2-bp` `NT` dinucleotide core mutations rather than `LTG`/`RTG` or `LDG`/`RDG` pairing specificity; it is explicitly out-of-scope for `11_bridge_rna_biophysics` and remains permanently sealed.
3. **Final Multi-Endpoint Family-Level Confirmation Rule:**
   - **`CONFIRMED`:** All **`6 / 6`** pre-registered endpoints (`E1`, `E2`, `E3`, `E4`, `E5`, `E6`) pass simultaneously.
   - **`PARTIAL`:** `>= 4 / 6` endpoints pass, including both matched-guide efficiency endpoints (`E1` and `E3`).
   - **`FALSIFIED`:** `< 4 / 6` endpoints pass OR either `E1` or `E3` fails.

---

## 4. Artifact SHA256 Lock Manifest (`AUDIT 1A` Pass 2)

*(Populated & verified via `--mode preflight` before committing the `v0.3` Pass 2 freeze.)*

| Artifact Path | SHA256 Digest |
|---|---|
| `workspaces/11_bridge_rna_biophysics/splits/target_splits.tsv` | `43ddcd08abcfb402262e567c105a2f25181495bd145b9860c7d5b9a6bf162d65` |
| `workspaces/11_bridge_rna_biophysics/splits/donor_splits.tsv` | `5ecb30a01facaae8beda0e720cf95ca1f364f10bbe70cfa8133c618bc029833a` |
| `workspaces/11_bridge_rna_biophysics/splits/core_splits.tsv` | `bc7b5adce8c4ab66d4ebd0017c7a0756aafb74b445605492d1cc3fb529a850cc` |
| `workspaces/11_bridge_rna_biophysics/scripts/run_confirmatory_eval.py` | `0e7739c17f9f9198a4701747df9d7e195c09893dead97ba1deb2e0248481f8ec` |
| `workspaces/11_bridge_rna_biophysics/results/v03_go_frozen_models.json` | `d82f454582359726a530679234918db08a7cbe679fd1fa2e80761bd9c9187382` |
| `workspaces/11_bridge_rna_biophysics/results/v03_frozen_gbdt.joblib` | `22984a1a087167e22fd4b640036b5310c39fefb8855ebe13995aa7b58a1da0e4` |
