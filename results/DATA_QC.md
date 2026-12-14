# Post-Ingestion `DEV` Data-Shape QC (`DATA_QC.md`) — `11_bridge_rna_biophysics`

- **Vault Continuity & Lock Guard:** Inherits verbatim single-salt (`Multicollis-maximalis::cld319_bridge_rna_epistasis::v1`) partition locked in [`splits/SPLIT_PROTOCOL.md`](../splits/SPLIT_PROTOCOL.md) (`splits/.vault_locked` `0444`). All parsers verify `.vault_locked` and exclude `VAL_DEV` & `VAULT_FINAL` on line 1. Zero canonical sequence, barcode, or connected-component family overlap exists across splits.

---

## 1. `DEV` Sample Sizes, Replicate Recovery & Noise Ceilings
| Screen (`DEV`) | Total `DEV` | Families (`DEV`) | Raw Replicate Source | Replicate Parity (`r` vs `MOESM3`) | Single-Rep $r_{12}^2$ (All / `mm=0` / `mm=1` / `mm=2`) | 2-Rep Spearman–Brown Ceiling (All / `mm=0` / `mm=1`) | Artifact |
|---|---:|---:|---|---:|---|---|---|
| **Target (`Fig. 4C`)** | `9,016` | `1,531` | `PRJNA1013328` R2 amplicons (`targetscreen_replicates.tsv`) | `0.9774` | `0.7801` / `0.7713` / `0.4164` / `0.1715` | `0.9380` / `0.9351` / `0.7844` | [`cld319/DATA_QC.md`](../../cld319_bridge_rna_epistasis/results/DATA_QC.md) |
| **Donor (`Fig. 5C`)** | `10,603` | `2,533` | `PRJNA1013328` `SRR25921750`–`54` (`donorscreen_replicates.tsv`, `100%` `DEV` coverage via 12-nt R1 anchor `AGTGAAACCAAC`) | `0.9597` (`rho=0.8687`) | `0.6773` / `0.6885` / `0.3984` / `0.3631` | `0.9029` / `0.9069` / `0.7739` | [`v01_donor_replicates_qc.json`](v01_donor_replicates_qc.json) |

---

## 2. Observed Data-Shape Pathologies (`DEV` Only)
1. **Severe `lod_floor` Censoring at Zero (`log10(CPM + 1) == 0`):**
   - **Target `DEV`:** `π_zero = 0.015` overall (`0.004` `mm=0` → `0.021` `mm=1` → `0.024` `mm=2`), sharp elbow in activity (`1.057 ± 0.780` `mm=0` → `0.254 ± 0.334` `mm=1` → `0.158 ± 0.180` `mm=2`; `1%`-trimmed SD `0.619` vs `0.662`).
   - **Donor `DEV`:** `π_zero = 0.260` overall (`0.138` `mm=0` → `0.319` `mm=1` → `0.620` `mm=2`), activity `1.042 ± 0.959` `mm=0` → `0.266 ± 0.512` `mm=1` → `0.050 ± 0.240` `mm=2`.
   - *Design Implication:* Naive tree splits (`GBDT`) split sub-floor covariates on noise near the zero elbow, while monotone cubic-spline SIM absorbs censoring curvature cleanly without distorting held-out `mm=1/2` predictions.
2. **Negligible MNAR Control-Library Dropout (`Target DEV`):** Only `1` oligo has `ctrl_cpm == 0`; `corr(ctrl_cpm, y == 0) = -0.0270`, `corr(ctrl_cpm, y) = +0.0085`.
3. **Biophysical Feature Matrix Collinearity Check & `v0.2` Hierarchical Block-L2 SPD Conditioning:**
   - The `v0.1` `305`-col matrix retained `fold_efe` (`r = -0.999998` vs `fold_dg_open_both`), `fold_mfe_minus_efe`, `fold_punp_right`, and `hsg_p6/p7/wc_bonds` duplicates, leading first-order L-BFGS to hit iteration caps.
   - Ablation on `DEV` confirmed that replacing `b54_dna + b54_is_wobble/purine + mm16_core_adjacent/arm_distal_end` with an unpenalized dummy-coded `T`-reference `231`-col basis degrades Target `mm=1` CV `R²` (`0.3953 -> 0.3573`), because symmetric Hierarchical Empirical Bayes shrinkage across `b54` core terms and sparse dinucleotide/mismatch blocks preserves mismatch generalization.
   - `v0.2` retains the **`299`-col Hierarchical Block-L2** basis (`86` Core + `213` Sparse, removing `fold_efe` and exact `F_HSG`/sum duplicates) and replaces L-BFGS with an **Exact Unclipped-Hessian Newton + SPD Gauss–Newton Fallback** solver (`H = (1/n) X^T diag(g'^2 + r g'') X + diag(lam)`, `maxIter = 200`, `gtol = 1e-7`), achieving `100%` convergence across every model and comparator in `4–38` iterations (`> 5×` headroom below cap; `0.0` weight/prediction diff across `GOMAXPROCS=1` vs `6`).
   - Negative-control `F_CTRL` sensitivity note: `Target DEV` residual sensitivity is `0.0013` (`0.6600` vs `0.6613`); on `Donor DEV`, adding `F_CTRL` lifts `mm=0` by `+0.0084` (`< 0.015` threshold), driven almost entirely by `ctrl_polyA4` (`>= 4` consecutive adenosines in the Donor-binding loop, `r = -0.0842` with `Donor mm=0` residuals, likely oligo synthesis slippage / RNase vulnerability).
4. **Coercion / Ingestion Integrity:** `0` coercion failures, `0` NaN/Inf values, and `100%` sequence-to-177nt bRNA and 31-bp genomic window assertion pass rates across all `9,016` Target `DEV` and `10,603` Donor `DEV` oligos.
