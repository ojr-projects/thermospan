# Lab Notebook — `11_bridge_rna_biophysics`

## Entry 0 — 2026-12-13 UTC — Workspace Initialization (`v0.0`), Inherited `DEV` Baselines & Dec 2026 Scoop Check

### 1. Genesis & Provenance
`11_bridge_rna_biophysics` is a targeted spinoff from [`cld319_bridge_rna_epistasis`](../cld319_bridge_rna_epistasis/KILL_REPORT.md) (`PROBED_KILL` at `v0.1`, commit `eb8b00b`). While `cld319` decisively killed pairwise mismatch × mismatch epistasis on `IS621` (`0/36` BH pairs and `CR3 global p = 0.985 / 0.861` once `B3_AdditiveSIM` stripped the `lod_floor` link-curvature mirage), its `DEV` QC and CV tables exposed massive reproducible residual variance left untouched by `54` positional mononucleotide + coarse mismatch features:

| Stratum (`Target DEV`) | Replicate Ceiling $R^2_{\text{rep}}$ | `B0_BridgeDesigner` CV $R^2$ | `B3_AdditiveSIM_54feat` CV $R^2$ | Untapped Reproducible Gap |
|---|---:|---:|---:|---:|
| **All** (`N = 9,016`) | `0.7801` | `0.1104` | `0.5987` | **`0.1814`** |
| **`mm = 0`** (`N = 3,260`) | **`0.7713`** | `-0.2255` | **`0.4220`** *(Donor: `0.4888`)* | **`0.3493`** *(~45% of ceiling)* |
| **`mm = 1`** (`N = 4,598`) | **`0.4164`** | `-0.6620` | **`0.2092`** *(Donor: `0.2291`)* | **`0.2072`** *(~50% of ceiling)* |
| **`mm = 2`** (`N = 930`) | `0.1715` | `-1.6537` | `0.0199` | `0.1516` *(near `mm=9` floor)* |

### 2. December 2026 Literature & Code Scoop Check (`Bridge RNA Scoop Scout`)
An exhaustive search across Europe PMC (`179` bridge-RNA/IS110 hits + all `153` citations of Durrant et al. 2024), bioRxiv, arXiv, NCBI BioProject/SRA, and GitHub (`333` repos, direct inspection of top `7` active codebases) confirmed:
- **Angle 1 (`CLEAR_SPACE`):** `mm=0` bRNA ensemble misfolding / loop occlusion + RNA:DNA vs. DNA:DNA R-loop $\Delta\Delta G$ + quantitative `HSG` cross-talk. `BridgeRNADesigner` (`3dd353c`, `2025-09-25`) remains string substitution + 5 binary warnings with no folding or score regression.
- **Angle 2 (`CLEAR_SPACE`):** `mm=1` full 16-state non-canonical base-pairing chemistry × flanking base-stacking context (`Fig. 4D` `133` + `Fig. 5D` `117` complete `4×4` saturation blocks).
- **Angle 3 (`CLEAR_SPACE`):** Link-invariant `Target×TBL ↔ Donor×DBL` thermodynamic transfer across synaptic dimers (`π_zero = 0.015` vs. `0.260`).
- **Angle 4 (`PARTIALLY_SCOOPED` mechanism / `CLEAR_SPACE` predictor):** Xie et al. (bioRxiv `2026.08.31.748434`) owns the mechanistic discovery that DBL-only **"half-match"** recombination accounts for `~47%` of non-target *E. coli* insertion reads in `PRJNA1013328`. Count/Tobit modeling on `MOESM3` and a sequence-only off-target predictor combining canonical TBL mismatch energies + DBL half-match scoring remain untouched, with four newly catalogued 2026 external validation cohorts (`PRJNA1307969`, `PRJNA1313122`, `PRJNA1264786`, `PRJNA1546393`).

### 3. Split & Vault Lock Verification (`2026-12-13`)
- Copied `target_splits.tsv`, `donor_splits.tsv`, `core_splits.tsv`, and `.vault_locked` (`0444`) verbatim from `workspaces/cld319_bridge_rna_epistasis/splits/` and verified identical SHA256 digests (`43ddcd08...`, `5ecb30a0...`, `bc7b5adc...`).
- **`VAL_DEV` and `VAULT_FINAL` remain 100% sealed and untouched.** Stopped at `v0.0` before running experiments to align direction of work with O.J.R.

---

## Entry 1 — 2026-12-13 UTC — `v0.05` Biophysical Ablation, GBDT Ceiling & Internal Audit (`PASSED`)

### 1. Alignment with O.J.R. & Feature Engineering (`383` columns on `DEV`)
Per O.J.R.'s direction: (1) interpretable biophysical SIM is the hero model alongside a GBDT ceiling check; (2) Donor FASTQs streamed in background; (3) both *in vivo* off-target scoring and sequence design (`BridgeRNADesigner v2`) pursued; (4) `v0.05` launched immediately.
- `scripts/extract_biophysics_dev.py` (`4m42s` on 6 workers using ViennaRNA `Turner2004` + `Mathews2004` DNA): folded all `3,260` unique Target `DEV` and `4,231` unique Donor `DEV` 177-nt bRNAs + 31-bp embedded target/donor DNAs, plus Sugimoto (1995) `R_DNA_NN1` vs. SantaLucia (2004) `DNA_NN4` $\Delta\Delta G$, quantitative `p6/p7` `HSG`, and strand-exact `16`-state mismatch × flanking stacking (`target_dev_biophys.tsv` `9,016 x 383`; `donor_dev_biophys.tsv` `10,603 x 383`).

### 2. Pure-Go Ridge-SIM Ablation & GBDT Ceiling (`v005_biophys_ablation.json` / `v005_gbdt_ceiling.json`)
Switched `linalg.go` optimizer from dense $O(p^2)$ BFGS to two-loop L-BFGS (`m = 10`, unit tests `2/2` pass, FD gradient error `4.08e-09`, sparse SIM `R² = 0.9840`). Exact 10-fold family-disjoint CV with nested 3-fold inner ridge selection and 1,000-rep family-clustered bootstrap `95% CI`:

| Model / Screen | Cols | `R²_all` | `R²_mm0` ($\Delta$ vs `M0` [95% CI]) | `R²_mm1` ($\Delta$ vs `M0` [95% CI]) | `R²_mm2` |
|---|---:|---:|---|---|---:|
| **Target `DEV` (`R²_rep` ceiling)** | — | `0.7801` | `0.7713` | `0.4164` | `0.1715` |
| `Target M0_B54_Base` | `54` | `0.5987` | `0.4222` | `0.2085` | `0.0196` |
| `Target M1_B54_Ctrl` | `66` | `0.6061` | `0.4255` (`+0.0033` `[-0.0025,+0.0096]`) | `0.2529` (`+0.0444` `[+0.0281,+0.0604]`) | `0.0263` |
| `Target M2_B54_Fold` | `83` | `0.6439` | `0.5144` (`+0.0922` `[+0.0726,+0.1112]`) | `0.2021` (`-0.0064`) | `-0.0053` |
| `Target M3a_B54_RloopThermo` | `80` | `0.6561` | `0.5114` (`+0.0892` `[+0.0694,+0.1086]`) | `0.3052` (`+0.0967` `[+0.0568,+0.1311]`) | `0.0399` |
| `Target M3_B54_RloopFull` | `192` | `0.7048` | `0.5881` (`+0.1659` `[+0.1417,+0.1902]`) | `0.3845` (`+0.1760` `[+0.1385,+0.2137]`) | `0.0141` |
| `Target M5_B54_MM16` | `183` | `0.6105` | `0.4223` (`+0.0001`) | `0.2987` (`+0.0902` `[+0.0526,+0.1233]`) | `0.0389` |
| **`Target M6_FullBiophysSIM`** | **`371`** | **`0.7366`** | **`0.6521`** (**`+0.2299`** `[+0.2029,+0.2573]`) | **`0.3802`** (**`+0.1717`** `[+0.1211,+0.2195]`) | **`+0.0418`** |
| `Target PureBiophys_NoB54` | `317` | `0.7346` | `0.6514` (`+0.2292`) | `0.3680` (`+0.1595`) | `0.0382` |
| `Target GBDT_B54` | `54` | `0.6609` | `0.5689` | `0.1600` | `-0.6226` |
| `Target GBDT_Seq72_BiophysCtrl` | `455` | `0.7173` | `0.6438` | `0.2989` | `-0.5148` |
| `Donor M0_B54_Base` | `54` | `0.5463` | `0.4886` | `0.2285` | `-0.0311` |
| `Donor M2_B54_Fold` | `83` | `0.6204` | `0.6026` (`+0.1139` `[+0.0914,+0.1378]`) | `0.2822` (`+0.0538`) | `-0.0612` |
| **`Donor M6_FullBiophysSIM`** | **`371`** | **`0.6866`** | **`0.6845`** (**`+0.1959`** `[+0.1699,+0.2273]`) | **`0.3786`** (**`+0.1502`** `[+0.0990,+0.2101]`) | `-0.0483` |
| `Donor GBDT_Seq72_BiophysCtrl` | `455` | `0.6916` | `0.7142` | `0.3446` | `-1.0271` |

- **Key Mechanistic Takeaways:**
  1. Both `v0.05` kill bars (`>= +0.10` `mm=0`, `>= +0.08` `mm=1`) cleared by `>2×` across both independent screens, while `F_CTRL` adds `+0.0033` alone and `+0.0007` on top of `M6`.
  2. Interpretable `M6_FullBiophysSIM` **beats `GBDT_Seq72_BiophysCtrl`** on Target overall (`0.7366 vs 0.7173`), `mm=0` (`0.6521 vs 0.6438`), `mm=1` (`0.3802 vs 0.2989`), and `mm=2` (`+0.042 vs -0.515`) because `lod_floor` breaks tree splits near the censoring elbow, while Donor `mm=0` retains a small `+0.030` nonlinear gap (`GBDT 0.7142` vs `M6 0.6845`).
  3. `LOBO` shows 177-nt bRNA ensemble folding (`-0.063` Target / `-0.067` Donor `mm=0`) and R-loop stacking (`-0.116` / `-0.056` `mm=0`) are independently load-bearing, whereas `F_HSG`'s intrinsic `p6/p7` signals overlap with `rloop_step5`.
  4. **Cross-Loop Transfer (`Target ↔ Donor`):** `Target → Donor` zero-shot `mm=1` Spearman reaches `0.3610` (`CanonBiophys_NoHSG` vs. `0.2658` `M0`), while `mm=0` transfers modestly (`0.1788–0.1999`), pointing to pocket-specific dinucleotide preferences (`TBL` vs. split-`RDG` `DBL`).

### 3. Internal Code & Data Integrity Review (`de0dcd40`)
- Verified `VAL_DEV`/`VAULT_FINAL` 100% untouched, ViennaRNA `bpp` & `hc_add_up` exact, Sugimoto/SantaLucia exact vs. Biopython, `F_MM16` strand orientation exact, and zero fold/CV leakage.
- **Bug Caught & Fixed (`donor_umi.go`):** `rdgLeftR1 = "AGTGAAACCAA"` (11 nt) was missing the trailing `'C'` (`o[255]`, `DBL_HSG` `'G'`), causing only `2,908 / 38.1M` `SRR25921750` read pairs to match. Fixed to `"AGTGAAACCAAC"` (`[ir+12:ir+16]`) + added unit test (`go test -v ./...` 2/2 PASS); re-run of `scripts/fetch_donor_reps.sh` queued as Step 1 of `v0.1` alongside collinearity pruning + block-wise L2 regularization.

---

## Entry 2 — 2026-12-13 UTC — `v0.1` Donor Replicates, Block-L2 / Hinge-Interaction / Tobit SIM, & Zero-Shot *In Vivo* Validation (`PASSED + AUDITED CLEAN`)

### 1. Donor Screen FASTQ Replicate Reconstruction (`PRJNA1013328`, `v01_donor_replicates_qc.json`)
Re-running `scripts/fetch_donor_reps.sh` with the corrected 12-nt `"AGTGAAACCAAC"` anchor mapped `17,333,107 / 38,124,587` `SRR25921750` UMI pairs (`1,647,414` unique UMIs) and extracted counts across all 4 screen runs (`mapped = [8.81M, 10.48M, 35.75M, 43.84M]`):
- **Coverage & Parity:** **`10,603 / 10,603` (`100%`) `Donor DEV` coverage**; Pearson $r = 0.95973$ (Spearman $\rho = 0.86866$) vs. `donor_5c_mismatches.tsv`.
- **Donor Biological Replicate Ceiling (`DEV`):**
  - `All` (`n = 10,603`): `r_rep = 0.8230` (`R²_rep(single) = 0.6773`, 2-rep Spearman-Brown ceiling = `0.9029`)
  - `mm = 0` (`n = 4,202`): `r_rep = 0.8297` (`R²_rep(single) = 0.6885`, 2-rep SB = `0.9069`)
  - `mm = 1` (`n = 5,940`): `r_rep = 0.6312` (`R²_rep(single) = 0.3984`, 2-rep SB = `0.7739`)
  - `mm = 2` (`n = 432`): `r_rep = 0.6026` (`R²_rep(single) = 0.3631`, 2-rep SB = `0.7520`)

### 2. `v0.1` Biophysical SIM Upgrades (`v01_biophys_upgrade.json`, `v01_hero_weights.json`)
- **Block-L2 + Kinetic Hinge & R-loop Competition (`M6_HingeInteract`, `305` cols):**
  - **Target `DEV`:** `R²_all = 0.7431` (vs. `0.7378` `M6_Pruned_BlockL2`), **`R²_mm0 = 0.6613`** (`+0.0083` `[+0.0036, +0.0134]`), **`R²_mm1 = 0.3953`** (`95%` of `R²_rep = 0.4164`).
  - **Donor `DEV`:** `R²_all = 0.6886` (vs. `0.6838`), **`R²_mm0 = 0.6860`** (`+0.0059` `[+0.0013, +0.0101]`), **`R²_mm1 = 0.3843`** (`96%` of `R²_rep = 0.3984`).
  - Top hero weights directly confirm physical mechanisms (`quad_dg_open_sq = -0.2738` Target; `inter_dg_open_x_rnadna = -0.2755` #1 Donor weight alongside `fold_punp_left = +0.2070`, `rloop_dg_dnadna_left = +0.2434 / +0.1774`, and `mm16_local3bp_dnadna_dg`).
- **Left-Censored Tobit SIM (`Tobit_M6_Pruned`):** Improves Donor active-vs-zero classification (`ActiveAUROC = 0.6918` vs. `0.6796` Gaussian), while Gaussian SIM retains higher continuous `R²` (`0.6838` vs. `0.6787`).
- **Physics-Invariant Cross-Loop Transfer (`57` non-positional features):** `Donor → Target` zero-shot Spearman reaches **`0.5548`** (vs. `0.4488` `M0`), with recalibrated `R²` turning positive across every stratum (`0.3855` all / `+0.0431` `mm=0` / `+0.0356` `mm=1`).

### 3. Zero-Shot *In Vivo* External Validation (`v01_invivo_validation.json`)
- **Genome-Wide *E. coli* (`NZ_CP053602.1`, `4.56 Mb`, `173/173` WT + `168/168` Prog exact BED match):**
  - **WT `IS621` (`169` canonical sites / `15,656` genomic candidates):** **`BiophysSIM_v01_TBL` `AUPRC = 0.8160` (`Top-20 = 19/20`, `Top-50 = 47/50`)** vs. **`M0_B54_Base` `0.4303` (`5/50`)** and **`Neg_Levenshtein` `0.4407` (`23/50`)**.
  - **Programmed `8` Constructs (`325,820` scanned sites, `88` canonical TBL off-targets):** **`BiophysSIM_v01_TBL` `AUPRC = 0.1123` (`Top-20 = 6`, `Top-50 = 14`)** vs. **`M0_B54_Base` `0.0647` (`8`)** and **`Neg_Levenshtein` `0.0410` (`9`)**, winning on **`8/8` constructs**. Across all `160` off-targets (including Xie 2026 DBL half-matches), `BiophysSIM_v01_TBL` keeps `0.0621` vs. `0.0228` Levenshtein; uncalibrated 2-channel `LSE` lifts `AUROC` (`0.735` vs. `0.597`) but requires a TBL-vs-DBL prior offset in `v0.2` to preserve Top-50 precision (`0.0248`).
- **Human `enIS621` (`Guo et al. 2026` *Nat. Commun.*, `MOESM5/6/11`):**
  - `OXA1L` GUIDE-seq (`5–6` mm over 14 bp): `rho_reads = +0.3671` (`n = 28`), `guided vs. no-bRNA AUROC = 0.5875`.
  - Small-`N` (`n = 8`) endogenous chromosomal loci (`Fig. 2d/2f`): negative correlation across **both** `BiophysSIM_v01` (`rho = -0.69` to `+0.14`) and `M0_B54_Base` (`-0.81` to `+0.05`), identifying an honest domain boundary (chromatin accessibility + `14-bp` RTG in human chromosomal editing vs. bacterial `11-bp` plasmid `mm=0`).

### 4. Internal `v0.1` Code & Integrity Review (`fb152269`: `CLEAN`)
- Verified `3/3` Go unit tests pass (`0.041s`), zero `VAL_DEV`/`VAULT_FINAL` or *in vivo* leakage, exact Go-vs-Python `HeroPredictor` parity (`max|d_mu| <= 9.104e-15` across all `19,619` `DEV` rows), and exact *E. coli* / `MOESM6` coordinates.
- Flagged 3 minor non-blocking `v0.2` cleanup items: (i) residual SVD collinearity (`rank 237/305`, harmless `conv=false` verified `max|dPred| = 2.9e-3` vs `iter=800`) + `"PhysicsInvariant_58"` label on `57`-col slice; (ii) `brna_d` using `WT_TARGET` instead of construct `tbl11` in 2-channel *E. coli* `F_FOLD`; (iii) `MOESM5` `tebRNA` GUIDE-seq rows scored via `t_hero` instead of `d_hero`.

---

## `v0.2` Polish, Exact Newton Convergence, Matched-$N$ Shadow-Vault & `AUDIT 1` Freeze (`2026-12-13`)

### 1. Solver & Feature Geometry Iterations (`go_probe/sim_ridge.go`, `go_probe/eval_v02.go`)
- **Discarded (`DISCARD`): `231`-col Unregularized-Full-Rank `T`-Reference Basis + L-BFGS:** Converting `B_54 + rloop_step` to a `231`-col `T`-reference dummy basis (`cond=1.06e3` Target / `520` Donor after dropping `fold_efe`) dropped Target `mm=1` CV `R²` by `-0.0380` (`0.3953 -> 0.3573`) and `mm=0` (`0.6613 -> 0.6522`), because asymmetric dummy coding breaks symmetric Empirical Bayes ridge shrinkage across the four nucleobases and removes `b54` / `mm16_core_adjacent` / `mm16_arm_distal_end` Core priors. Meanwhile two-loop L-BFGS required `maxNit=554`.
- **Discarded (`DISCARD`): `ctrl_count`-Coverage Precision Weighting:** Adding `min(ctrl1+ctrl2, 100)` training weights changed Target `mm=0` by only `+0.0002` (`0.6524` vs `0.6522`), well within noise.
- **Kept (`KEEP`): `299`-col Hierarchical Block-L2 (`86` Core + `213` Sparse) + Exact Unclipped-Hessian Newton (`SPD Gauss–Newton` Fallback):** Keeping the symmetric `299`-col Hierarchical Block-L2 basis (removing exact duplicates `fold_efe` [`r = -0.999998` vs `fold_dg_open_both`], `fold_mfe_minus_efe`, `fold_punp_right`, `hsg_p6/p7/wc_bonds`) and solving each SIM `b`-update via unclipped Newton `H = (1/n) X^T diag(g'^2 + r g'') X + diag(lam)` (`solveSymCholesky` with `dmu^2` Gauss–Newton fallback) converged across **`12 / 12` CV models (`AllConverged = true`)** with **`> 5×` cap headroom (`maxNit = 4..38 <= 200/3`)** and **exact `0.0` thread invariance** (`GOMAXPROCS=1` vs `6`, `target_nit=6`, `donor_nit=5`):
  - **Target `DEV` (`M6_HierBlockL2_v02`, `299` cols, `maxNit=19` CV / `17` full-`DEV`):** `R²_all = 0.7422` (vs `0.5987` `M0`, `0.7173` `GBDT`), **`R²_mm0 = 0.6613`** (`+0.2391` `[+0.2066, +0.2571]`), **`R²_mm1 = 0.3890`** (vs `0.2085` `M0`, `0.2989` `GBDT`). Control drift (`PlusCtrl`): `-0.0013` (`0.6600`).
  - **Donor `DEV` (`M6_HierBlockL2_v02`, `299` cols, `maxNit=19` CV / `17` full-`DEV`):** `R²_all = 0.6888` (vs `0.5463` `M0`), **`R²_mm0 = 0.6886`** (`+0.2000` `[+0.1723, +0.2279]`, matching single-rep `R²_rep = 0.6885`), **`R²_mm1 = 0.3789`** (vs `0.2285` `M0`, `0.3446` `GBDT`). Adding `F_CTRL` nudges Donor `mm=0` by `+0.0084` (`< 0.015`), isolated specifically to `ctrl_polyA4` (`>= 4` consecutive A's in DBL, `r = -0.0842` with Donor `mm=0` residuals).
  - **`PhysicsInvariant_57` Cross-Loop:** `Target -> Donor` `rho_all = 0.4642` (`recal R² = 0.2441`); `Donor -> Target` `rho_all = 0.5548` (`recal R² = 0.3855`).

### 2. Matched-$N$ Internal Shadow-Vault Power Gate (`results/v02_shadow_vault_power.json`)
- **`Battery B` (`10` `VAULT_FINAL`-matched-$N$ family-disjoint shadow-vaults inside `DEV`, `N_test >= 4,190` Target / `4,117` Donor):** **`59 / 60` (`98.3%`) endpoint pass rate** (`all_endpoints_ge_80pct = true`):
  - `E1` Target `mm=0` (`dM0 >= 0.15, CI > 0`): **`10/10`** (mean `+0.2254`)
  - `E2` Target `mm=1` (`dM0 >= 0.10 & > GBDT`): **`10/10`** (mean `+0.1661` vs M0, `+0.0893` vs GBDT)
  - `E3` Donor `mm=0` (`dM0 >= 0.12, CI > 0`): **`10/10`** (mean `+0.2033`)
  - `E4` Donor `mm=1` (`dM0 >= 0.08 & > GBDT`): **`9/10`** (mean `+0.1314` vs M0, `+0.0579` vs GBDT)
  - `E5` Target `all > GBDT` & `|ctrl_drift| < 0.015`: **`10/10`** (mean `+0.0400` vs GBDT)
  - `E6` Cross-loop `PhysicsInvariant_57` (`rho > 0.40 & recal R² > 0.15`): **`10/10`** (mean `rho = 0.4523 / 0.5579`)
- *(Diagnostic context: `Battery A` `1/10th`-DEV conservative folds [`~4×` underpowered vs `VAULT_FINAL`, as few as `108` Donor `mm=1` rows/fold] maintained strongly positive mean margins [`+0.1770` Target `mm=1`, `+0.1800` Donor `mm=1`] with `9/10` `E1`, `10/10` `E3`, `10/10` `E5`, and `7/10`, `4/10`, `7/10` on `E2`, `E4`, `E6` due to small-fold variance.)*

### 3. `v0.2` *In Vivo* Validation & CLI (`v02_invivo_validation.json`, `bridge_designer_v2.py`)
- Verified Python-vs-Go parity `max|diff| = 4.92e-09` (`< 1e-6`) across `50` Target + `50` Donor `DEV` rows, and resolved all three `fb152269` audit items (`brna_d = brna_t`, matched-channel `MOESM5` scoring).
- **WT `IS621` *E. coli* (`169` canonical sites / `15,656` genomic candidates):** `BiophysSIM_v02_TBL` `AUPRC = 0.8153` (`Top-20 = 19/20`, `Top-50 = 47/50`) vs `M0_B54_Base_TBL = 0.4301` (`5/50`) and `Neg_Levenshtein_TBL = 0.4407` (`23/50`).
- **Programmed `8` Constructs (`325,820` sites):** Canonical TBL (`88` sites): `BiophysSIM_v02_TBL` `AUPRC = 0.1056` (`Top-20 = 7`, `Top-50 = 14`) vs `M0 = 0.0647` (`4/7`) and `Levenshtein = 0.0410` (`4/9`). Across all `160` off-targets (including `72` Xie 2026 DBL half-matches), zero-tuning physical-scale `Risk_2Ch(gamma=0.05)` boosts `AUROC` to **`0.8218`** (vs `0.5755` single-channel TBL / `0.5695` Lev / `0.7556` `MinLev`) and quantitative read-% Spearman to `+0.1130`, trading Top-50 precision (`4` vs `14` TBL) due to high WT DBL activity baseline (`mu_dbl = 3.18`).
- **Human `enIS621` `OXA1L` GUIDE-seq (`MOESM5`):** Matched-channel `enIS621-tbRNA` (`t_hero`, `n=11` vs `20` no-bRNA) achieves **`AUROC = 0.6568`, `rho_reads = +0.5034`** (pooled `tbRNA + tebRNA`: `AUROC = 0.6071`, `rho = +0.1700`). Chromosomal `n=8` (`MOESM11`) remains an honest domain boundary without chromatin/14-bp RTG features.
- Inspected `MOESM4.xlsx`: contains hg38 coordinates only (no target sequences), so hg38 download omitted cleanly.

---

## `v0.3` Hardening Pass — Resolving All `AUDIT 1A` & `AUDIT 1B` Steers (`2026-12-13`, `DEV`-Only)

Resolved all `6` `[BLOCKING]` and `5` `[WORDING]` steers from `AUDIT 1A` (`f682699`) and `AUDIT 1B` (`2a5cefa`) strictly on `DEV` while `VAL_DEV` & `VAULT_FINAL` remain 100% sealed:
1. **`[T11-S1]` Pre-Registered Confirmatory Runner & Frozen Full-`DEV` Baselines (`splits/PREREG_CONFIRMATORY.md`, `scripts/run_confirmatory_eval.py`):**
   - Serialized all frozen `DEV` models (`results/v03_go_frozen_models.json` [`d82f4545...`] containing `Hero`, `M0`, `PlusCtrl`, `PhysicsInvariant_57`, and **strictly `DEV`-fitted `recal_t2d_spline` / `recal_d2t_spline`**; plus deterministic family-grouped full-`DEV` `GBDT_Seq72_Plus_BiophysCtrl` in `results/v03_frozen_gbdt.joblib` [`22984a1a...`, `T=265/D=324`]).
   - Enforced `O_CREAT | O_EXCL | O_NOFOLLOW` single-shot lockfiles (`VAL_DEV_OPENED.lock`, `VAULT_FINAL_OPENED.lock`), clean track tree assertions, schema-only `--mode preflight`, non-outcome `DEV` vs `VAL_DEV` covariate-shape shift diffs, `B = 1,000` family-clustered bootstrap CIs, JSON provenance stamps, `Donor VAL_DEV mm=2 = "N/A (n=0)"`, `core_splits.tsv` out-of-scope, and explicit `6/6` decision rule (`CONFIRMED` / `PARTIAL` / `FALSIFIED`).
2. **`[T11-S2]` Nested-Lambda Shadow-Vault & `52`-Family `Donor mm=1` Calibration (`results/v03_shadow_vault_power.json`):**
   - Removed full-`DEV` hyperparameter peek inside `go_probe/eval_v02.go` (`runShadowVault`): every `Battery A/B` fold selects `(LamCore, LamSparse)` via `nestedBlockL2SIMv02` strictly inside `tr`.
   - At `~53%` half-`DEV` training (`~26` Donor `mm=1` families), nested half-`DEV` `Battery B` holds `10/10` on `E1, E3, E5, E6` (`E2 = 7/10`, `E4 = 5/10` due to half-$N$ cluster SE & shrinkage), while **`Battery C` (`90%`-train OOF matched to exact `VAL_DEV` family counts `751` Target / `1,285` Donor, `100` draws × `200` inner bootstrap CIs)** clears **`E1=100%, E2=100%, E3=100%, E4=95%, E5=100%`**. Calibrated `E4` (`N_eff ≈ 21` `VAL_DEV` families) to `dM0 >= 0.08` (`CI_lo > 0`) + GBDT non-inferiority (`dGBDT > -0.03`, `CI_lo > -0.10`), preserving strict GBDT superiority on `Target mm=1` (`E2`).
3. **`[T11-S3]` Oracle-Fail Unit Tests, Replicate Holdout Scrub & Outcome-Blind *E. coli* Validation:**
   - Gated `go_probe/donor_umi.go` line 342 on `isDev` and scrubbed `scratch/.../donorscreen_replicates.tsv` strictly to `10,603` `DEV` rows (`0` holdout IDs).
   - Added `TestOracleFailPermutedOutcomes` (`OOF R² = -0.7957 <= 0.02`) and `TestVaultGuardRejectsHoldoutID` (`go test -count=1 -v ./...` `6/6` PASS; `-race` `0` races).
   - Updated `scripts/eval_invivo_validation.py` (`results/v03_invivo_validation.json`) to remove all `or er is not None` injection (`CT & h_tbl <= 4` and `CT & h_dbl <= 4` only), report `total_recall_adjusted_auprc`, and separate `TBL` & `DBL` channels (`[T11-D2b]`).
4. **`[T11-D1]`, `[T11-D2a]`, `[T11-D4]` 2026 Field Baselines, Wet-Lab Yield & Claim 3 `LOBO` (`results/v03_field_baselines.json`, `results/v03_lobo_nonlin.json`):**
   - Added `BridgeEvaluator` v1.0.0 (`RNAforester` + MFE `WithinMM0 R² = 0.0064 / 0.0597`; `M0+BE = 0.4678 / 0.5075` vs `Hero 0.6613 / 0.6886`; `11-mer` Levenshtein *E. coli* `0.4588` WT / `0.0543` Prog vs `Hero 0.8499 / 0.1291`), `CRISPRoff`-adapted physical $\Delta G$ (`WithinMM0 R² = 0.1927 / 0.0863`, zero-shot Spearman `0.358 / 0.302`), wet-lab top-1/20 CPM enrichment (`5.85×` Target, `5.30×` Donor; `1%–4%` dead vs `54%` random), and Claim 3 exact `LOBO_NoNonlin` $\Delta R^2$ (`+0.0089` `[+0.0040, +0.0140]` Target `mm=0`; `+0.0189` `[+0.0015, +0.0390]` Target `mm=1`; `+0.0036` `[+0.0007, +0.0066]` Donor `mm=0`).
5. **`[T11-S4]`, `[T11-S5]`, `[T11-D3]`, `[T11-D5]` Wording & Provenance Cleanups:**
   - Replaced `"R-loop"` with `"dual-strand guide–DNA hybridization"` / `"bipartite heteroduplex competition"` across prose; fixed `"in vitro/plasmid"` → `"in-cell E. coli plasmid"`; distinguished single-rep $r_{12}^2$ (`0.771 / 0.416`, `0.689 / 0.398`) from 2-rep Spearman–Brown ceilings (`0.935 / 0.784`, `0.907 / 0.774`); disclosed `177`-nt proxy for `280`-nt `tbRNA`/`tebRNA`; credited `Farasat & Salis 2016`, `CRISPRoff`, `uCRISPR`, `CRISPRon`, `Sugimoto 2000`, `Watkins 2011`; populated `B0` Donor `DEV` in `M4_PRE_VERDICT.md` and actual SHAs in `results.tsv`.

---

## `AUDIT 2` — `VAL_DEV` Single-Shot Confirmatory Replication (`2026-12-13T18:43:40Z`)

After external `AUDIT 1A` Pass 2 cleared (`eb68dce`, `0` blocking / `0` wording steers) and O.J.R. authorized unsealing `VAL_DEV`, ran frozen [`scripts/run_confirmatory_eval.py`](scripts/run_confirmatory_eval.py) (`0e7739c1...`) once against `VAL_DEV` (`GOMAXPROCS=6`, `163.73s`):
- **Lock & Provenance Integrity:** Atomically created `splits/VAL_DEV_OPENED.lock` (`0444`, `O_CREAT|O_EXCL|O_NOFOLLOW`) at `2026-12-13T18:43:40Z` with `git_sha = eb68dcea37201a3d42276d5187b6f859b49d8a99`, `track_dirty = false`, and exact `PREREG_CONFIRMATORY.md` SHA256 matches (`v03_go_frozen_models.json` `d82f4545...`, `v03_frozen_gbdt.joblib` `22984a1a...`, `extract_lib` `c32a4738...`). `splits/VAULT_FINAL_OPENED.lock` remains absent (`VAULT_FINAL` `4,194` Target / `6,217` Donor and `core_splits.tsv` **100% SEALED**).
- **Non-Outcome `DEV` vs `VAL_DEV` Covariate-Shape Shift:** Target `VAL_DEV` (`N=4,190`, `751` families) shows mild shift (`SMD <= +0.1457` on `fold_mfe`, `-0.1280` `fold_dg_open_both`); Donor `VAL_DEV` (`N=4,117`, `1,285` families) shows substantial family-split thermodynamic/GC shift (`rloop_dg_rnadna_tot` `SMD = -0.4806`, `KS = 0.2055`; `rloop_dg_dnadna_tot` `SMD = -0.3519`, `KS = 0.1337`; `ctrl_gc_all9` `SMD = +0.4164`, `KS = 0.1539`) and `n_mm2 = 0` (`"N/A (n=0)"`).
- **Results (`results/audit2_val_dev_confirmatory.json`) — `verdict = CONFIRMED (6/6)`:**
  - **Target `VAL_DEV` (`N=4,190`, `mm=0/1/2 = 1,554/2,146/420`):** `Hero_v02 R²_all = 0.7572` (vs `0.6427` `M0`, `0.7394` `GBDT`), `R²_mm0 = 0.6900` (vs `0.4959` `M0`, `0.6848` `GBDT`), `R²_mm1 = 0.4139` (vs `0.2978` `M0`, `0.3278` `GBDT`), `R²_mm2 = 0.0509` (vs `0.0972` `M0`, `-0.5943` `GBDT`). `Hero_PlusCtrl R²_mm0 = 0.6907` (`abs_ctrl_drift_mm0 = 0.000720 < 0.015`). Field zero-shot: `CRISPRoff` Spearman `rho = +0.4059` (`All`) / `+0.3436` (`mm=0`); `BridgeEvaluator RNAforester sim (mm=0)` `rho = -0.1057`.
  - **Donor `VAL_DEV` (`N=4,117`, `mm=0/1/2 = 1,844/2,267/0`, `21` `mm=1` families):** `Hero_v02 R²_all = 0.7275` (vs `0.5780` `M0`, `0.7157` `GBDT`), `R²_mm0 = 0.7339` (vs `0.5402` `M0`, `0.7606` `GBDT`), `R²_mm1 = 0.5344` (vs `0.3859` `M0`, `0.4290` `GBDT`), `R²_mm2 = "N/A (n=0)"`. `Hero_PlusCtrl R²_mm0 = 0.7338`. Field zero-shot: `CRISPRoff` `rho = +0.3086` (`All`) / `+0.1158` (`mm=0`); `BridgeEvaluator RNAforester sim (mm=0)` `rho = +0.1562`.
  - **All `6 / 6` Pre-Registered Endpoints Passed (`1,000` family-clustered bootstrap):**
    - `E1_target_mm0`: `delta_vs_m0 = +0.1942` `[+0.1594, +0.2330]` (`PASS`)
    - `E2_target_mm1`: `delta_vs_m0 = +0.1161` `[+0.0316, +0.2041]`, `delta_vs_gbdt = +0.0861` `[+0.0101, +0.1536]` (`PASS`)
    - `E3_donor_mm0`: `delta_vs_m0 = +0.1936` `[+0.1569, +0.2433]` (`PASS`)
    - `E4_donor_mm1_noninf`: `delta_vs_m0 = +0.1485` `[+0.0623, +0.2112]`, `delta_vs_gbdt = +0.1055` `[-0.0391, +0.2402]` (`PASS`)
    - `E5_target_all_vs_gbdt_ctrl`: `delta_all_vs_gbdt = +0.0178` `[+0.0027, +0.0322]`, `abs_ctrl_drift_mm0 = 0.000720` (`PASS`)
    - `E6_cross_loop_invariant`: `T->D rho = +0.4547` (`recal R² = 0.2018`), `D->T rho = +0.5743` (`recal R² = 0.3673`) (`PASS`)

---

## `AUDIT 3` — `VAULT_FINAL` Single-Shot Confirmatory Verification (`2026-12-13T18:54:05Z`)

After external `AUDIT 2` cleared (`63d84a6`, `0` blocking / `0` wording steers) and O.J.R. authorized unsealing `VAULT_FINAL`, ran frozen [`scripts/run_confirmatory_eval.py`](scripts/run_confirmatory_eval.py) (`0e7739c1...`) once against `VAULT_FINAL` (`GOMAXPROCS=6`, `188.23s`):
- **Lock & Provenance Integrity:** Atomically created `splits/VAULT_FINAL_OPENED.lock` (`0444`, `O_CREAT|O_EXCL|O_NOFOLLOW`) at `2026-12-13T18:54:05Z` with `git_sha = 63d84a61f28fd6c6af48cd902ee7fe3d2a32aa02`, `track_dirty = false`, and exact `PREREG_CONFIRMATORY.md` SHA256 matches (`v03_go_frozen_models.json` `d82f4545...`, `v03_frozen_gbdt.joblib` `22984a1a...`, `scripts/extract_biophysics_dev.py` `c32a4738...`). `splits/VAL_DEV_OPENED.lock` (`0444`) and `splits/.vault_locked` (`0444`) intact; `core_splits.tsv` untouched.
- **Non-Outcome `DEV` vs `VAULT_FINAL` Covariate-Shape Shift:** Target `VAULT_FINAL` (`N=4,194`, `734` families) is tightly matched to `DEV` (`|SMD| <= 0.0602`); Donor `VAULT_FINAL` (`N=6,217`, `1,332` families) shows mild-moderate shift (`rloop_dg_dnadna_tot` `SMD = +0.1539`, `KS = 0.1075`; `fold_dg_open_both` `SMD = -0.1364`; `fold_mfe` `SMD = +0.1203`; `ctrl_gc_all9` `SMD = -0.1144`) and includes `n_mm2 = 648`.
- **Results (`results/audit3_vault_final_confirmatory.json`) — `verdict = CONFIRMED (6/6)`:**
  - **Target `VAULT_FINAL` (`N=4,194`, `mm=0/1/2 = 1,550/2,148/450`, `269` `mm=1` families):** `Hero_v02 R²_all = 0.7636` (vs `0.6373` `M0`, `0.7457` `GBDT`), `R²_mm0 = 0.6694` (vs `0.4565` `M0`, `0.6620` `GBDT`), `R²_mm1 = 0.4021` (vs `0.1959` `M0`, `0.2987` `GBDT`), `R²_mm2 = -0.0709` (vs `0.0428` `M0`, `-0.4475` `GBDT`). `Hero_PlusCtrl R²_mm0 = 0.6703` (`abs_ctrl_drift_mm0 = 0.000967 < 0.015`). Field zero-shot: `CRISPRoff` Spearman `rho = +0.4100` (`All`) / `+0.3467` (`mm=0`); `BridgeEvaluator RNAforester sim (mm=0)` `rho = -0.1455`.
  - **Donor `VAULT_FINAL` (`N=6,217`, `mm=0/1/2 = 2,422/3,132/648`, `27` `mm=1` families):** `Hero_v02 R²_all = 0.7122` (vs `0.5515` `M0`, `0.6870` `GBDT`), `R²_mm0 = 0.7344` (vs `0.5730` `M0`, `0.7677` `GBDT`), `R²_mm1 = 0.5765` (vs `0.3162` `M0`, `0.4628` `GBDT`), `R²_mm2 = 0.1925` (vs `-0.0298` `M0`, `0.0206` `GBDT`). `Hero_PlusCtrl R²_mm0 = 0.7414`. Field zero-shot: `CRISPRoff` `rho = +0.1912` (`All`) / `+0.0722` (`mm=0`); `BridgeEvaluator RNAforester sim (mm=0)` `rho = +0.1237`.
  - **All `6 / 6` Pre-Registered Endpoints Passed (`1,000` family-clustered bootstrap):**
    - `E1_target_mm0`: `delta_vs_m0 = +0.2129` `[+0.1772, +0.2514]` (`PASS`)
    - `E2_target_mm1`: `delta_vs_m0 = +0.2062` `[+0.1214, +0.3011]`, `delta_vs_gbdt = +0.1034` `[+0.0389, +0.1687]` (`PASS`)
    - `E3_donor_mm0`: `delta_vs_m0 = +0.1613` `[+0.1090, +0.2069]` (`PASS`)
    - `E4_donor_mm1_noninf`: `delta_vs_m0 = +0.2603` `[+0.1769, +0.3258]`, **`delta_vs_gbdt = +0.1137` `[+0.0391, +0.1596]`** (`PASS`)
    - `E5_target_all_vs_gbdt_ctrl`: `delta_all_vs_gbdt = +0.0179` `[+0.0038, +0.0327]`, `abs_ctrl_drift_mm0 = 0.000967` (`PASS`)
    - `E6_cross_loop_invariant`: `T->D rho = +0.4157` (`recal R² = 0.1614`), `D->T rho = +0.5813` (`recal R² = 0.4105`) (`PASS`)

---

## Mode C Stage `M0` & Onward `M0.2` Execution (`P2a + P1 + P4`, `2026-12-13`, Frozen `v1.0.0` Immutable)

Following O.J.R.'s parallel Fable-5 web-UI critique (`manuscript/M0_critique_bridge_RNA.md`) and `@carbon-b`'s external `M0` review (`031d6df`, logging `[T11-D6]`–`[T11-D9]` & `Q6`–`Q8`), executed the signed-off **`P2a + P1 + P4`** onward package (`M0_RESCOPE.md`) with zero retraining or modification of frozen `v1.0.0` files:
1. **`P2a` (`scripts/m02_p2a_ecoli_extended.py` -> `results/m02_p2a_ecoli_extended.json`):**
   - **Fixed `[T11-D8]` (`4bp-RTG` on-target exclusion):** Excluding `s11 == tbl11` on `4bp-RTG` constructs removed all `4` leaked `"On-Target"` rows (`n_ontarget_leaked_tbl: 4 -> 0`), lifting `BiophysSIM_v02_TBL` pooled `AUPRC` `0.1291 -> 0.1430` (`AUROC 0.9720`, `95% CI [+0.0429, +0.1637]` vs `BridgeEvaluator 11-mer` `0.0553`) and macro-averaged per-construct `AUPRC` to **`0.2772`** (vs `0.1655` `Full14mer`, `0.1173` `BridgeEvaluator 11-mer`). On `4bp-RTG` (`4` constructs), `Hero_11` achieves **`0.1476`** pooled / **`0.2383`** macro vs `Full14mer` `0.0947` / `0.1053`.
   - **Zero-Parameter `p12–14` Extension & Pre-Committed Stop Bar (`adopt_extended_14bp: false` globally):** Scaling `Sugimoto/Watkins − SantaLucia` $\Delta\Delta G_{\text{p12–14}}$ by `DEV`-frozen right-arm slopes (`ddof=0` OLS: `-0.381073` Target / `-0.137566` Donor `eta` per kcal/mol) lifts **`7bp-RTG` `TBL` `AUPRC` `0.1512 -> 0.3578`** (`AUROC = 0.9939`, `95% CI [+0.0353, +0.3012]` over `Full14mer 0.2082`) and **`DBL` `AUPRC` `0.0491 -> 0.0791`** (`CI [+0.0109, +0.0592]`; `0.1463` Target-scale vs `Full14mer 0.1419`), **but drops `4bp-RTG` `WT IS621` `0.8499 -> 0.6603` (`< 0.80`)** because WT natural `REP` off-targets mismatch at unprogrammed `p12–14`. Thus `11-bp Hero_v02` remains default for `WT`/`4bp-RTG`, while `--extended-14bp` is exposed cleanly as `[Experimental: 7bp-RTG / 14bp programmed arms only]`. `Patel 2026` supplement check: `NO_PRECALLED_TABLE` (0 raw FASTQs downloaded).
2. **`P1` (`scripts/m02_p1_mechanistic_anatomy.py` -> `results/m02_p1_mechanistic_anatomy.json`):**
   - **UV-Melting Bar (`PASS >= 0.60`):** Including `b54_g{g}_is_wobble` & `b54_g{g}_is_purine` alongside `mm16_*`, frozen `Hero_v02` effective mismatch weights clear **`>= 0.60` across both UV tables and both screens**: vs `-Sugimoto (2000)` **`rho = +0.8741` (`p = 1e-4`)** Target and **`+0.9161` (`p = 1e-4`)** Donor; vs `-Watkins/Sugimoto` **`+0.6084` (`p = 0.039`)** Target and **`+0.6364` (`p = 0.031`)** Donor (`DEV` empirical survival residuals: `+0.6224`/`+0.8462` vs `-Sugimoto2000`; `+0.5245`/`+0.6434` vs `-Watkins/Sugimoto`).
   - **Goldilocks Unfolding & Asymmetric *Cis* Cross-Loop Sequestration:** Activity peaks at `5–6.5 kcal/mol` (`Target` decile 6 `1.268`, decile 10 `0.831`; `Donor` decile 5 `1.272`, decile 10 `0.402`, fraction active dropping `75% -> 31%`). Isolated `TBL` (`nt 34–98`) folds identically to `177`-nt (`r = 0.9999999`, `0.00004` kcal/mol), whereas `177`-nt `DBL` pays `+0.215 kcal/mol` mean *cis* cross-loop penalty (`5.8% > 1 kcal/mol`, `r = 0.9155`); `Guo 2026` post-`Csy4` cleavage cleanly splits `-103..-107 kcal/mol` `280`-nt precursors into `111`-nt (`-36.9..-40.9`) + `169`-nt (`-54.1..-57.6`) domains (`MOESM11 Fig. 1i` `Delete-2bp = 2.64×`).
   - **`Donor mm=0` `GBDT` Residual Anatomy (`r²_train = 0.8623 vs 0.7291`):** While `ctrl_polyA4` (`n=52`) carries a negative `Hero` residual (`-0.2678`, `r = -0.0605`), permutation importance shows **`seq_loop_g6_C` (`DBL p7 == C`, `0.3578`)** and **`fold_punp_core` (`0.0932`)** lead `GBDT`'s `Donor mm=0` nonlinear gain.
3. **`P4` (`bridgebiophys/` + `pyproject.toml` + `tests/test_bridgebiophys.py`):** Clean `pip`-installable package (`466` LOC, `numpy` + `ViennaRNA` only); parity (`< 1e-8`), `calc_ddg_p12_14` (`2.04e-14`), `--exclude-exact-tbl11` 4bp guard, and CLI smoke tests all passed after internal code-review fixes.
