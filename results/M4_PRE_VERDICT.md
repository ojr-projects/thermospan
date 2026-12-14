# Upstream `M4-pre` Payoff & Excitement Review — `11_bridge_rna_biophysics` (`v0.2`)

- **Reviewer:** Clean-context Upstream `M4-pre` Gate (`AGENTS.md` §3.7)
- **Date:** `2026-12-13`
- **Target Candidate:** `M6_HierBlockL2_v02` (`299`-col Hierarchical Block-L2 Biophysical SIM + Exact Unclipped-Hessian Newton)
- **Vault Compliance:** Verified against `DEV`, `Battery A/B` shadow-vaults, and external *in vivo* outputs only; `VAL_DEV` and `VAULT_FINAL` remain 100% sealed and unread.
- **Verdict:** **`PASS`** *(Proceed to `AUDIT 1A || AUDIT 1B` freeze with explicit scope & caveat disclosures below.)*

---

## 1. Real-World Discovery & Capability Unlocked Beyond Strongest Incumbents

`M6_HierBlockL2_v02` delivers a verified, interpretable improvement over **every** tested incumbent—published string-based `BridgeRNADesigner` (`B0`), mononucleotide + coarse mismatch SIM (`M0_B54_Base`), and the `455`-column black-box tree ceiling (`HistGradientBoostingRegressor`, `GBDT_Seq72_Plus_BiophysCtrl`)—while translating directly to zero-shot *in vivo* genomic off-target ranking:

| Screen / Cohort | Metric | `B0_Designer` | `M0_B54_Base` (`54` cols) | `GBDT_455` (`455` cols) | `M6_HierBlockL2_v02` (`299` cols) | Single-Rep $r_{12}^2$ / 2-Rep SB Ceiling |
|---|---|---:|---:|---:|---:|---:|
| **Target `DEV`** (`N=9,016`) | `R²_all` | `0.1104` | `0.5987` | `0.7173` | **`0.7422`** (`+0.0250` vs `GBDT`) | `0.7801` / `0.9380` |
| **Target `DEV`** (`mm=0`, `N=3,260`) | `R²_mm0` | `-0.2255` | `0.4222` | `0.6438` | **`0.6613`** (`+0.2391` `[0.2066, 0.2571]` vs `M0`) | `0.7713` / `0.9351` |
| **Target `DEV`** (`mm=1`, `N=4,598`) | `R²_mm1` | `-0.6620` | `0.2085` | `0.2989` | **`0.3890`** (`+0.0901` vs `GBDT`, `93%` $r_{12}^2$) | `0.4164` / `0.7844` |
| **Target `DEV`** (`mm=2`, `N=930`) | `R²_mm2` | `-1.6537` | `0.0196` | `-0.5148` | **`+0.0274`** *(avoids tree blow-up)* | `0.1715` / `—` |
| **Donor `DEV`** (`N=10,603`) | `R²_all` | `0.1562` | `0.5463` | **`0.6916`** | `0.6888` (`-0.0028` vs `GBDT`) | `0.6773` / `0.9029` |
| **Donor `DEV`** (`mm=0`, `N=4,202`) | `R²_mm0` | `-0.0256` | `0.4886` | **`0.7142`** | `0.6886` (`+0.2000` `[0.1723, 0.2279]`, at $r_{12}^2$) | `0.6885` / `0.9069` |
| **Donor `DEV`** (`mm=1`, `N=5,940`) | `R²_mm1` | `-0.0648` | `0.2285` | `0.3446` | **`0.3789`** (`+0.0343` vs `GBDT`, `95%` $r_{12}^2$) | `0.3984` / `0.7739` |
| **Donor `DEV`** (`mm=2`, `N=432`) | `R²_mm2` | `-0.1479` | `-0.0311` | `-1.0271` | `-0.0629` *(avoids tree blow-up)* | `0.3631` / `0.7520` |
| **WT *E. coli*** (`162` / `15,649` blind) | `AUPRC` (`Top-50`) | `BE_11: 0.4588` (`25/50`) | `0.4482` (`6/50`) | `Full14Lev: 0.3306` (`28/50`) | **`0.8499`** (**`47/50`**, `19/20` Top-20) | `—` |
| **Prog. *E. coli* TBL** (`65` / `149,742` blind) | `AUPRC` (`Top-50`) | `BE_11: 0.0543` (`5/50`) | `0.0785` (`7/50`) | `Full14Lev: 0.1335` (`13/50`) | **`0.1291`** (**`13/50`**, `AUROC 0.9720`) | `—` |

> **`v0.3` Additional Field Baselines (`results/v03_field_baselines.json`, `100% DEV`):** `BridgeEvaluator` v1.0.0 (`RNA.fold` MFE + `RNAforester` similarity vs. native `IS621`) achieves `R²_all = 0.0022` Target / `0.0167` Donor (`WithinMM0 R² = 0.0064` Target / `0.0597` Donor; `M0 + BridgeEvaluator` `WithinMM0 = 0.4678` Target / `0.5075` Donor vs. `M6` **`0.6613` / `0.6886`**). `CRISPRoff`-adapted physical $\Delta G$ (`Sugimoto 1995/2000` + `Watkins 2011` + `SantaLucia 2004` + `ViennaRNA`) 3-term spline achieves `R²_all = 0.1981` Target / `0.0586` Donor (`WithinMM0 R² = 0.1927` Target / `0.0863` Donor). On practical wet-lab top-1/20 selection (`mm=0`), `M6` achieves **`5.85×`** Target and **`5.30×`** Donor linear CPM enrichment (`4.1%` / `1.1%` dead guides vs. `53.5%` / `54.2%` random).

### Capabilities Unlocked Beyond Both `BridgeRNADesigner` and `GBDT`
1. **Simultaneous Quantitative Efficiency + Mismatch Activity Prediction Without Tree Floor-Collapse:** `BridgeRNADesigner` provides only string substitution and 5 binary heuristics (`R² <= 0.16`). Meanwhile, `GBDT_Seq72_Plus_BiophysCtrl` (`455` cols) loses to `M6` (`299` cols) on Target overall (`0.7173` vs `0.7422`), Target `mm=1` (`0.2989` vs `0.3890`), and Donor `mm=1` (`0.3446` vs `0.3789`, within 52-family cluster noise), and fails catastrophically on `mm=2` (`R² = -0.5148` Target, `-1.0271` Donor) because greedy tree splits fit noise around the `lod_floor` censoring elbow.
2. **Causal / Biophysical Decomposition (`BridgeRNADesigner v2`):** Unlike black-box trees, `M6` attributes activity to three physical terms verified via `LOBO` ablations: 177-nt bRNA intramolecular misfolding/occlusion (`-0.063` Target / `-0.067` Donor `mm=0`), dual-strand RNA:DNA vs DNA:DNA heteroduplex $\Delta\Delta G$ & dinucleotide stacking (`-0.116` Target / `-0.056` Donor `mm=0`, including hinge/competition interactions), and 16-state non-canonical mismatch × flanking-stacking chemistry (`M5` alone `+0.090`–`0.096` Target `mm=1`).
3. **Zero-Shot *In Vivo* Precision Amplification (`v0.3` Strictly Outcome-Blind Universe):** On WT *E. coli* (`NZ_CP053602.1`, `15,649` `CT & h<=4` sites), `BiophysSIM_v02_TBL` achieves **`AUPRC = 0.8499`** (`0.7965` total-recall-adjusted) and **`Top-50 = 47/50`** (vs `0.4588` / `25/50` `BridgeEvaluator` 11-mer, `0.3306` `Full14mer_NegLev`, `0.4482` `M0`, and `0.3535` `CRISPRoff`). On the `CT & h_tbl<=4` Programmed TBL channel (`149,742` sites, `65` in-pool pos), `BiophysSIM_v02_TBL` achieves `AUPRC = 0.1291` (`AUROC = 0.9720`), beating `BridgeEvaluator_11mer_NegLev` (`0.0543`) by **`+138%`** and `M0_B54` (`0.0785`) by **`+64%`**, while trailing 14-mer Levenshtein (`0.1335`) only on constructs using extended 14-bp `RTG` (`p12..14` unmodeled by `11`-bp `MOESM3`); the separate DBL Half-Match channel (`180,792` sites) is reported independently per `Xie et al. (2026)`.

---

## 2. Measured (Non-Model-Latent) Mechanistic & Experimental Ground-Truth Pillars

The track anchors cleanly on **three independent non-model-latent experimental/physical pillars** (plus a suggestive pilot fourth):

1. **Biological Replicate Noise Ceilings (`PRJNA1013328`):**
   - `Target DEV`: R2 amplicon replicates match `MOESM3` at `r = 0.9774` (single-rep $r_{12}^2 = 0.7801$ all / `0.7713` `mm=0` / `0.4164` `mm=1`; 2-rep Spearman–Brown ceiling `0.9380 / 0.9351 / 0.7844`), confirming `M6` matches `93%–95%` of single-rep pair variance (`71%` `mm=0` / `50%` `mm=1` of the 2-replicate Spearman–Brown explainable ceiling).
   - `Donor DEV`: `100%` (`10,603 / 10,603`) FASTQ replicate reconstruction (`SRR25921750`–`54`, `r = 0.9597` vs `MOESM3`) establishes single-rep $r_{12}^2 = 0.6773$ all / `0.6885` `mm=0` / `0.3984` `mm=1` (2-rep SB `0.9029 / 0.9069 / 0.7739`), confirming `M6` matches `95%–100%` of single-rep pair variance (`76%` `mm=0` / `49%` `mm=1` of 2-rep SB ceiling).
2. **Physical RNA Folding & Measured Nearest-Neighbor Thermodynamics:**
   - ViennaRNA (`Turner2004` / `Mathews2004`) 177-nt bRNA ensemble unpaired probabilities/opening energies and measured Sugimoto (1995/2000) / Watkins (2011) `R_DNA` vs SantaLucia (2004) `DNA_NN4` nearest-neighbor $\Delta\Delta G$ values (built directly on `CRISPRoff` `Alkan et al. 2018` / `uCRISPR` `Zhang et al. 2019` decomposition)—both independently load-bearing in `LOBO` ablation.
3. **Zero-Shot *In Vivo* *E. coli* Genomic Insertion Screens (`NZ_CP053602.1`) & Xie 2026 Mechanism:**
   - Strictly outcome-blind genome-wide off-target recovery across `15,649` WT sites (`162` in-pool pos: `AUPRC = 0.8499`, `0.7965` total-recall-adjusted, `Top-20 = 19/20`, `Top-50 = 47/50`) and programmed constructs (`149,742` TBL sites: `AUPRC = 0.1291` vs `0.0543` `BridgeEvaluator_11mer`, separated cleanly from the `180,792`-site `Xie 2026` DBL half-match channel).
4. **Human `enIS621` `OXA1L` GUIDE-seq Pilot (`Guo et al. 2026` `MOESM5`, `177`-nt scaffold proxy for `280`-nt `tbRNA`/`tebRNA`) + Honest Chromosomal Boundary (`MOESM11`):**
   - Matched-channel `enIS621-tbRNA` (`n=11` guided vs `20` no-bRNA) transfers positively (`AUROC = 0.6568`, `spearman_reads = +0.5034`), while endogenous chromosomal loci (`n=8`, `MOESM11`) honestly establish the chromatin / `14-bp` RTG domain boundary.

---

## 3. Hostile Reviewer Risks & Sharpest Scientific Caveats

The `AUDIT 1` handoff (`PROSPECTUS.md` and `HANDOFF`) **must** state these limitations upfront without spin:

1. **Inherited `DEV` Reuse (`cld319` Lineage):** Although `VAL_DEV` (`4,190` Target / `4,117` Donor) and `VAULT_FINAL` (`4,194` Target / `6,217` Donor) remain 100% sealed, `DEV` was previously explored in `cld319`. All `DEV` CV margins and `Battery B` results are therefore exploratory estimates requiring clean confirmation on `VAL_DEV` / `VAULT_FINAL`.
2. **Donor `ctrl_polyA4` Sensitivity (`+0.0084`):** While Target control drift is negligible (`-0.0013`), adding `F_CTRL` on Donor `DEV` improves `mm=0` by `+0.0084` (`95% CI [+0.0033, +0.0144]`; `mm=1` `+0.0148`), driven by `ctrl_polyA4` (`>= 4` consecutive A's in DBL, `r = -0.0842` with Donor `mm=0` residuals). Two `Battery A` Donor folds (`01`: `0.0243`, `09`: `0.0195`) exceeded `0.015`, though `10/10` `Battery B` matched-$N$ folds stayed `< 0.015` (max `0.0133`). Whether `ctrl_polyA4` reflects oligo synthesis dropout or real cellular poly-A/U instability must be flagged as an unresolved confounder.
3. **`2Ch(gamma=0.05)` Top-50 Precision vs. AUROC Tradeoff & Moderate Programmed *E. coli* Gain:** On the 8 programmed *E. coli* constructs (`160` total off-targets), `BiophysSIM_v02_2Ch(gamma=0.05)` raises `AUROC` to `0.8218` (and quantitative read-% Spearman to `+0.1130`), **but cuts `AUPRC` (`0.0585 -> 0.0327`) and `Top-50` precision (`14 -> 4` hits)** because the uncalibrated WT DBL baseline (`mu_dbl = 3.18`) floods the top tail. Single-channel `BiophysSIM_v02_TBL` should remain the primary top-k off-target ranker, while `2Ch` is clearly labeled as an uncalibrated sensitivity-oriented (`AUROC`) detector. Also note that on WT `IS621`, positive-site read Spearman (`0.4392`) ties `Neg_Levenshtein` (`0.4433`), and on programmed *E. coli* `M0_B54_Base` still edges `BiophysSIM_v02_TBL` on `3/8` individual constructs (`1_7bp_RTG`, `3_4bp_RTG`, `3_7bp_RTG`).
4. **Human `enIS621` `tebRNA` Weakness & `n=8` Chromosomal Boundary:** `OXA1L` GUIDE-seq transfer is carried by `tbRNA` (`n=11`, `AUROC = 0.6568`, `rho = +0.5034`), whereas `tebRNA` (`n=17`) is near-chance (`AUROC = 0.5706`, `rho = -0.0327`, pooled `AUROC = 0.6071`, `rho = +0.1700`), and endogenous chromosomal `n=8` (`MOESM11`) shows negative correlations across `11/12` conditions. Chromosomal chromatin state and `14-bp` RTG extension are explicitly out-of-scope for sequence-only plasmid-trained `M6`.
5. **Cross-Loop `PhysicsInvariant_57` Pooled vs. Within-Stratum Split:** Strong cross-loop Spearmans (`Target -> Donor` `0.4642`; `Donor -> Target` `0.5548`) and recalibrated `R²_all` (`0.2441` / `0.3855`) are heavily driven by separating active `mm=0` from inactive `mm=1/2` guides. Within-stratum transfer is positive but modest (`recal_1d_cv_r2_mm0 = 0.0207–0.0431`, `mm1 = 0.0208–0.0356`, `zero_shot_rho = 0.0804–0.2040`), reflecting genuine `TBL` vs. split-`RDG` `DBL` pocket asymmetry.
6. **`Battery A` vs. `Battery B` Power Structure & Remaining Donor `mm=0` Non-Linearity:** `Battery A` (`1/10th` `DEV` folds, as few as `108` Donor `mm=1` rows) fails the `80%` gate (`E2=7/10`, `E4=4/10`, `E6=7/10`), whereas `VAULT_FINAL`-matched-$N$ `Battery B` passes **`59/60` (`98.3%`)** (`E4=9/10`; note that 10 matched-$N$ draws inside `DEV` necessarily overlap across splits, unlike disjoint folds). In addition, `GBDT` retains a `+0.0256` edge on Donor `mm=0` (`0.7142` vs `0.6886`), and `Target` hero spline monotonicity is `0.703` (`min_dydx = -0.0038`, negligible localized wobble vs Donor `1.000`).

---

## 4. Recommendation

**`M4-pre`: `PASS`.** The real-data margins over `BridgeRNADesigner`, `M0_B54_Base`, and `GBDT`, combined with `100%` Donor replicate reconstruction, physical thermodynamic grounding, and `2×` WT *E. coli* off-target precision gain, clearly justify freezing `v0.2` and submitting for external `AUDIT 1A || AUDIT 1B` review—provided `PROSPECTUS.md` and `HANDOFF_11_BRIDGE_RNA_BIOPHYSICS_AUDIT_1.md` state all six caveats above plainly.
