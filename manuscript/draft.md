# Loop unfolding, dual-strand heteroduplex competition and mismatch chemistry shape IS621 bridge RNA insertion efficiency and bacterial off-target specificity

Oliver J. Rimington

December 2026

## Abstract

**Motivation:** IS110 bridge RNAs direct scarless DNA recombination via bispecific target-binding and donor-binding loops for programmable bacterial genome rewriting. Unlike single-stranded CRISPR R-loops, prototype IS621 pairs each RNA loop simultaneously with both DNA strands. Yet over half of sequence-matched guides fall below 10 counts per million (CPM), heuristic tools cannot rank quantitative efficiency, and single-mismatch or donor half-match insertions remain widespread off-target liabilities.

**Results:** We built a regularised biophysical single-index model decomposing loop unfolding, dual-strand heteroduplex competition and strand-exact mismatch chemistry across 38,337 IS621 oligo pairs, supplemented by development donor replicate counts reconstructed from raw sequencing reads. Across independent validation and test sets, the model recovers 72%–81% of two-replicate reliability on matched guides, far exceeding mononucleotide and structural baselines. On single-mismatch variants governing off-target tolerance, it outperforms gradient-boosted trees by 0.09–0.11 in explained variance while avoiding tree extrapolation collapse on target double mismatches, whereas trees narrowly edge matched donor guides. Retrospective top-candidate pool selection lifts recombination yield 5.3–5.9-fold and sharply cuts inactive guides. Model-derived mismatch weights recover experimental RNA–DNA UV-melting energetics, positional sensitivity maps onto IS621 cryo-EM contacts, and domain folding reveals asymmetric intramolecular donor-loop sequestration. Zero-shot *Escherichia coli* genomic scanning nearly doubles wild-type precision (AUPRC 0.85 versus 0.46), whereas an opt-in distal extension improves long-arm programmed targets at the cost of wild-type specificity and fails mammalian chromosomal transfer.

**Conclusion:** Intramolecular unfolding, dual-strand competition and mismatch chemistry govern reproducible IS621 efficiency and prokaryotic off-target hierarchy, embodied in the open scorer ThermoSpan.

---

## 1. Introduction

IS110 insertion sequences encode compact RNA-guided serine-like transposases that direct scarless DNA integration, excision and inversion without generating double-strand breaks [1, 2]. Rather than using an external protein-bound guide complex to recognise a single target strand, each non-coding bridge RNA folds into two modular internal loops—a target-binding loop (TBL) and a donor-binding loop (DBL)—that autonomously recognise both substrate DNAs around a central dinucleotide core [1, 2]. While engineered variants (enIS621) and divergent orthologues such as ISCro4 have begun extending RNA-guided recombination into mammalian cells and plants [3–6], prototype IS621 has rapidly emerged as a workhorse engine for prokaryotic genome rewriting—supporting 142-kb insertions, megabase inversions, pathway replacements and multi-phyla gut-microbiome editing [7]. Concurrently, natural IS110 elements disseminate antimicrobial-resistance loci spanning up to 100 kb through flexible mismatch tolerance and asymmetric half-match recognition [8, 9], and metagenomic surveys continue to uncover diverse bridge RNA loop architectures across uncultivated bacteria [10].

Despite rapid biological progress, sequence-to-function prediction for bridge RNAs lags behind their engineering utility [11]. In pooled *Escherichia coli* plasmid screens, more than half of strictly sequence-matched guides fall below 10 counts per million (CPM), yet existing design tools target qualitative candidate-site filtering rather than quantitative efficiency regression: BridgeRNADesigner flags five binary sequence rules [1], and BridgeEvaluator computes RNAforester tree-alignment similarity to the native 177-nt IS621 fold (invoking RNAfold internally solely to obtain dot-bracket trees) alongside leading 11-mer edit counts [7, 12]. Because neither tool is designed to rank continuous insertion yield among matched guides, they do not resolve quantitative efficiency or distinguish which single-mismatch sites—hundreds of which appear per candidate bacterial locus [7]—or donor-loop half-match sites, which drive nearly half of non-target genomic insertions in *E. coli* [8], pose genuine off-target risk.

Mechanistically, IS621 recognition differs fundamentally from CRISPR–Cas effectors, where unified statistical-thermodynamic models balancing guide RNA unfolding, RNA–DNA hybridisation and duplex DNA melting have transformed quantitative on- and off-target prediction [13–16] on top of established heteroduplex and homoduplex nearest-neighbour enthalpy–entropy tables [17–20]. High-resolution cryo-EM structures of the IS621 synaptic tetramer (PDB: 8WT6, 8WT7 and 8WT8) show that each bridge loop does not displace a single-stranded R-loop [2]. Instead, both the left guide segment (LTG in TBL; LDG in DBL) and the right guide segment (RTG in TBL; RDG in DBL) base-pair simultaneously with their complementary bottom and top DNA target strands flanking the central CT core, coupled via a hand-shake guide (HSG) conformational switch at positions 6–7 [21] and assembled as a *trans*-dimer of two 177-nt RNA molecules [2]. Moreover, time-resolved structures reveal that IS621 insertion proceeds through a bent U-shaped synaptic complex roughly 2,000-fold faster and conformationally distinct from linear X-shaped excision [21], setting it apart from stem-loop-gated orthologues such as ISPpu10 and top-strand-dominant pathways such as CazIS110-1 [22, 23].

To close this predictive gap for IS621 insertion, we built ThermoSpan, an interpretable biophysical single-index model across 38,337 barcoded IS621 oligo pairs [1] supported by raw-read replicate reconstruction of the donor development library. By combining full-length RNA partition-function folding [24, 25], dual-strand heteroduplex competition and 16-state strand-exact mismatch chemistry with a floor-saturating cubic-spline link, ThermoSpan outperforms structural, physical and mononucleotide baselines across two independent held-out cohorts, exceeds 455-feature gradient-boosted trees on off-target single mismatches, quantitatively recovers optical UV-melting energetics and structural contacts, and translates zero-shot to genome-wide two-channel *E. coli* off-target prioritisation while clarifying clear boundaries in double-mismatch targets, native 4-bp versus extended 7-bp right-target guides, and mammalian chromosomal transfer.

---

## 2. Results

### 2.1 Quantitative landscape of IS621 insertion efficiency, floor censoring and failure of existing heuristics

We assembled 17,400 target-loop (target substrate paired with TBL) and 20,937 donor-loop (donor substrate paired with DBL) insertion efficiency measurements from high-throughput pooled *E. coli* plasmid recombination screens [1]. To prevent shared substrate motifs, guide sequences or barcodes from inflating apparent accuracy, all oligos containing up to two mismatches were clustered into sequence-family connected components (3,016 target and 5,150 donor families) and partitioned into strictly disjoint development, independent validation and independent test sets (Methods; Supplementary Table S1). Because published donor supplementary tables reported only aggregate counts, we re-mapped 38.1 million paired-end sequencing reads from BioProject PRJNA1013328 using an exact 12-nt RDG anchor, recovering replicate counts for all 10,603 development donor pairs (Pearson $r = 0.96$ against published totals; Extended Data Fig. 1a). Establishing biological repeatability shows that two-replicate Spearman–Brown ceilings reach 0.935 for matched target guides and 0.907 for matched donor guides (pairwise inter-replicate $r_{12}^2 = 0.771$ and $0.688$), declining to 0.784 and 0.774 on single-mismatch variants; on double mismatches, pairwise inter-replicate target repeatability falls near the detection noise floor ($r_{12}^2 = 0.172$), whereas donor pairs retain a two-replicate ceiling of 0.752 ($r_{12}^2 = 0.363$; Supplementary Table S1).

Two pervasive features govern this recombination landscape (Fig. 1a–d). First, even among strictly Watson–Crick matched guides, measured recombination spans three orders of magnitude and concentrates heavily near the sequencing detection threshold: over half of matched guides fall below the 10 counts per million (CPM) low-yield cutoff (matched medians 7.95 and 6.60 CPM, distinct from the > 1 CPM minimal-detection rate in Fig. 3c), and zero-activity censoring rises in the donor screen from 13.8% in matched guides to 62.0% in double mismatches (Supplementary Table S1). Second, this sharp lower-bound floor induces pronounced curvature between thermodynamic propensity and log-transformed activity, distorting additive linear fits and causing flexible tree models to fit sub-floor noise (Fig. 1b,d). Testing whether existing qualitative filters can proxy quantitative efficiency across this distribution reveals clear limits: BridgeRNADesigner binary sequence rules account for negative explained variance on development folds, while a structural comparator augmenting BridgeEvaluator's RNAforester native-fold similarity with its internally computed global RNA minimum free energy explains under 6% of matched-guide variance, and native-fold similarity correlates negatively with matched target recombination across all cohorts (Spearman $\rho = -0.11$ to $-0.15$; Fig. 1c and Supplementary Table S2). Selecting the top decile by native-fold similarity raises low-yield (< 10 CPM) target guides from 53.5% to 64.7% (0.44-fold yield relative to random), suggesting that preserving the wild-type target fold subtly impedes active loop engagement.

To model dual-strand recombination cleanly while accounting for censoring, we constructed a 299-feature regularised biophysical single-index model across four energy blocks: intramolecular 177-nt RNA and DNA folding [24, 25], dual-strand heteroduplex versus DNA–DNA competition across both guide arms [17, 20], nonlinear unfolding-versus-hybridisation interaction and hinge terms, and positional identity plus strand-exact RNA–DNA mismatch chemistry (Fig. 1a,d). Projecting features onto a scalar energetic propensity $\eta_i = \mathbf{x}_i^\top \boldsymbol{\beta}$ and mapping through a joint floor-saturating cubic-spline link $g(\eta_i)$ with hierarchical block-$L_2$ regularisation directly separates equilibrium strand-exchange physics from sequencing floor censoring. Critically, the 54-feature mononucleotide comparator shares this identical spline-link solver, isolating thermodynamic signal cleanly from nonlinear censoring correction.

![Figure 1](../figures/fig1.png)

**Fig. 1 | Quantitative recombination landscape, detection-floor censoring and biophysical single-index formulation.** **a**, Structural contrast between a CRISPR–Cas9 single-stranded R-loop (top) and IS621 dual-strand recognition (middle; PDB: 8WT6–8WT8) pairing bottom-strand left guides (LTG or LDG, p1–p7) with top-strand hand-shake switch (HSG, p6–p7) and right guides (RTG or RDG, p10–p11; extended p12–p14) around the central CT core (p8–p9), projected through four thermodynamic blocks onto index $\eta$ and spline $g(\eta)$ (bottom). **b**, Empirical recombination distributions ($\log_{10}(\text{CPM} + 1)$) across the target-loop ($n = 9,016$ of $17,400$) and donor-loop ($n = 10,603$ of $20,937$) development cohorts within the 38,337-oligo library stratified by mismatch count, showing below-axis zero-floor fractions alongside two-replicate Spearman–Brown ceilings (SB) and pairwise inter-replicate $R^2$ noise floors ($r_{12}^2$). **c**, Failure of published heuristic scorers: matched-guide rank correlations (top) and top-one-of-twenty low-yield inactive-guide (< 10 CPM) selection rates anchored to the 53.5% random target expectation (bottom). **d**, Fixed development cubic-spline censoring links mapping latent index $\eta$ to observed target (left) and donor (right) activity across nine quantile knots.

### 2.2 Biophysical single-index modelling beats sequence, structural and tree baselines across independent held-out sets

Across both independent held-out validation and test cohorts (18,718 pairs total with zero cross-split sequence-family overlap; covariate shift diagnostics in Supplementary Table S3), ThermoSpan achieves strong out-of-sample generalisation and satisfies all six pre-specified evaluation contrasts (Table 1 and Fig. 2a–c). Among matched guides, ThermoSpan explains 66.9%–69.0% of target variance and 73.4% of donor variance on held-out sets—capturing 72%–81% of the two-replicate Spearman–Brown ceiling. This represents consistent $R^2$ gains of $+0.16$ to $+0.21$ over the spline-matched mononucleotide baseline across both screens and cohorts (all 95% bootstrap intervals above zero; Supplementary Table S3), while far surpassing mononucleotide-plus-BridgeEvaluator models and CRISPRoff-adapted energy baselines (Fig. 2b and Supplementary Table S2).

The decisive advantage of explicit physical parameterisation emerges on single-mismatch variants, which represent the primary evolutionary and bacterial off-target regime. On held-out cohorts, ThermoSpan achieves $R^2 = 0.402$–$0.414$ on target single mismatches and $0.534$–$0.576$ on donor single mismatches (around half of the two-replicate ceiling). Across target single mismatches, ThermoSpan outperforms the 455-feature gradient-boosted tree model (GBDT) by $+0.086$ on validation and $+0.103$ on test (both 95% confidence intervals strictly positive); on donor single mismatches, it leads trees by $+0.114$ across the 27 test families (strictly positive 95% CI), though across the smaller 21-family validation subset the $+0.105$ point margin crosses zero (95% CI $-0.039$ to $+0.240$; Table 1, Fig. 2a,b and Supplementary Table S3). Conversely, GBDT maintains a slight edge solely on matched donor guides ($0.761$–$0.768$ versus $0.734$) and suffers severe negative extrapolation collapse on target double mismatches ($-0.594$ validation and $-0.448$ test). ThermoSpan resists tree collapse and achieves positive test generalisation on donor double mismatches ($0.192$), though target double-mismatch prediction fails out-of-distribution (test $R^2 = -0.071$ versus $+0.043$ mononucleotide; Supplementary Note 1).

Modular ablations demonstrate that all thermodynamic blocks are independently load-bearing (Fig. 2c and Supplementary Table S2). On matched development cross-validation, adding 177-nt unfolding energetics alone lifts mononucleotide $R^2$ by $+0.092$ (target) and $+0.112$ (donor), and dual-strand heteroduplex stacking contributes a further $+0.074$ and $+0.018$ before mismatch chemistry and nonlinear competition complete the model ($+0.239$ and $+0.200$ net gains). Leave-one-block-out removal of the five nonlinear unfolding–hybridisation terms significantly reduces explained variance across both screens, whereas appending 12 sequence-composition controls alters matched-guide accuracy by under $0.001$ (Supplementary Table S3). Selecting the top-ranked candidate from random pools of 20 matched guides enriches linear yield 5.85-fold for targets and 5.30-fold for donors, cutting inactive guides to 4.1% and 1.1% (Fig. 2d).

**Table 1 | Held-out predictive performance across independent IS621 target and donor validation and test cohorts.**

| Cohort & screen | Variant class ($N$) | Two-rep ceiling | ThermoSpan ($R^2$) | Mononucleotide ($R^2$) | Trees GBDT ($R^2$) | Unfitted CRISPRoff ($\rho$) | BridgeEvaluator ($\rho$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Target validation | All (4,190) | 0.938 | **0.757** | 0.643 | 0.739 | 0.406 | — |
| Target validation | Matched (1,554) | 0.935 | **0.690** | 0.496 | 0.685 | 0.344 | −0.106 |
| Target validation | Single-mismatch (2,146) | 0.784 | **0.414** | 0.298 | 0.328 | — | — |
| Target validation | Double-mismatch (420) | — | 0.051 | **0.097** | −0.594 | — | — |
| Target test | All (4,194) | 0.938 | **0.764** | 0.637 | 0.746 | 0.410 | — |
| Target test | Matched (1,550) | 0.935 | **0.669** | 0.456 | 0.662 | 0.347 | −0.146 |
| Target test | Single-mismatch (2,148) | 0.784 | **0.402** | 0.196 | 0.299 | — | — |
| Target test | Double-mismatch (450) | — | −0.071 | **0.043** | −0.448 | — | — |
| Donor validation | All (4,117) | 0.903 | **0.727** | 0.578 | 0.716 | 0.309 | — |
| Donor validation | Matched (1,844) | 0.907 | 0.734 | 0.540 | **0.761** | 0.116 | 0.156 |
| Donor validation | Single-mismatch (2,267) | 0.774 | **0.534** | 0.386 | 0.429 | — | — |
| Donor test | All (6,217) | 0.903 | **0.712** | 0.551 | 0.687 | 0.191 | — |
| Donor test | Matched (2,422) | 0.907 | 0.734 | 0.573 | **0.768** | 0.072 | 0.124 |
| Donor test | Single-mismatch (3,132) | 0.774 | **0.576** | 0.316 | 0.463 | — | — |
| Donor test | Double-mismatch (648) | 0.752 | **0.192** | −0.030 | 0.021 | — | — |

*Values report out-of-sample $R^2$ (for trained regression models) or zero-shot Spearman $\rho$ (for unfitted baselines) with zero sequence-family overlap across splits. Two-rep ceiling denotes the development two-replicate Spearman–Brown reliability ($R_{\text{SB}}^2$). Donor validation contains zero double-mismatch clusters due to four indivisible backbone families (Methods). Best model per row is in bold; dashes denote strata where baseline outputs are undefined or not pre-evaluated.*

![Figure 2](../figures/fig2.png)

**Fig. 2 | Out-of-sample accuracy, block ablations and retrospective wet-lab enrichment.** **a**, Cohort-stability range-stem plot comparing $R^2$ across development, validation and held-out test sets for ThermoSpan, spline-matched mononucleotide regression and gradient-boosted trees across variant strata. **b**, Development cross-validated $R^2$ and family-clustered 95% confidence margins against published physical/structural comparators and within-matched baselines. **c**, Left: matched-versus-single-mismatch progression across development cross-validation from the 54-feature mononucleotide spline baseline through BridgeEvaluator structure (56 features), 16-state mismatch chemistry (159 features), 177-nt unfolding (80 features), dual-strand stacking (163 features) and the full 299-feature ThermoSpan model. Right: leave-one-block-out $\Delta R^2$ for the five nonlinear competition terms. **d**, Retrospective top-one-of-twenty selection from matched guide pools showing mean fold CPM enrichment and reduction in low-yield dead-guide (< 10 CPM) rate.

### 2.3 Learned biophysical weights recover solution UV-melting mismatch chemistry, cryo-EM contacts and asymmetric *cis* loop sequestration

To confirm that ThermoSpan learns genuine physical energetics rather than statistical dataset artefacts, we extracted effective linear weights across all 12 non-canonical RNA–DNA mismatch chemistries directly from the fixed models without re-fitting and correlated them against independent solution UV-melting thermodynamics [18, 19] (Fig. 3a and Supplementary Table S4). Model weights strongly recover optical melting destabilisation penalties from Sugimoto et al. [18] (Spearman $\rho = 0.87$ target, $\rho = 0.92$ donor; permutation $p = 1.0 \times 10^{-4}$) and remain significant against the combined Watkins and Sugimoto reference table ($\rho = 0.61$ and $0.64$, both $p < 0.04$). Partial mismatch indicator weights elevate both wobble pairings above all ten non-wobble lesions ($\rho = 0.87$–$0.92$) while severely penalising pyrimidine–pyrimidine clashes such as rC·dC and rU·dC, and full duplex-competition predictions resolve strand-asymmetric wobble tolerance—where rG·dT strongly out-survives inverted rU·dG ($+0.286$ versus $+0.056$ adjusted predicted residual on target; $+0.363$ versus $+0.126$ on donor)—because rG·dT melts a weaker dA:dT substrate base pair than dG:dC for rU·dG (Supplementary Table S4).

Mapping positional single-mismatch sensitivity and local loop unpairedness weights across positions p1–p11 onto IS621 cryo-EM structures (PDB: 8WT6, 8WT7 and 8WT8) [2, 21] demonstrates direct structural congruence (Fig. 3b and Supplementary Table S5). Mismatch penalties peak near the dinucleotide cleavage junction and hand-shake ratchet—at p6–p7 where top-strand TBL U82/A81 and DBL U167/G166 mediate the post-strand-exchange conformational switch alongside bottom-strand LTG/LDG (mean drop $\Delta y = -0.80$ at target p6 and $-0.76$ at donor p7; latent $\Delta\eta = -0.86$ and $-1.14$), at RuvC core readouts p8–p9 (G63, A61, N84), and at right-arm p10 adjacent to S241 and the D11–E60–D102–D105 active site ($\Delta y = -0.91$ target, $-0.80$ donor). Conversely, distal transposase hydrophobic wedges (Y264, M265, M268 at p1 and p14) and native wobble nucleotides (TBL G53 at p4; DBL G161 at p12) display distinct tolerance signatures, while diverging unpairedness signs at p10–p11 precede the flipped-out donor-specific U159–U160 bulge residing between p12 (G161) and p13 (U158) in RDG, distal to p11.

Stratifying matched guides by full-length 177-nt RNA unfolding cost ($\Delta G_{\text{open}}$) resolves the physical mechanism underlying the threshold nonlinear terms (Fig. 3c and Supplementary Table S5). Recombination peaks inside an optimum window near 5–6.5 kcal/mol before dropping steeply above 8 kcal/mol (> 1 CPM minimal-detection active fraction falling from 75% to 31% in the donor top decile and from 88% to 71% in target). Comparing intact 177-nt folding against isolated target (nt 34–98) and donor (nt 109–177) domain folds across 600 guides per screen explains why deep traps arise asymmetrically (Fig. 3d): TBL folds virtually independently of the remainder of the transcript ($r > 0.9999$, $< 0.0001$ kcal/mol mean *cis* penalty), whereas DBL incurs substantial *cis* cross-loop sequestration ($+0.215$ kcal/mol mean, $5.8\%$ exceeding 1 kcal/mol, $r = 0.916$). Consistent with this mechanism, folding 280-nt engineered human scaffolds [3] confirms that Csy4 cleavage separates overly stabilised precursors into autonomous 111-nt and 169-nt domains, providing a physical rationale consistent with why trimming 2 bp boosts activity 2.64-fold before deeper stem deletion collapses editing ($0.09$-fold) [3].

![Figure 3](../figures/fig3.png)

**Fig. 3 | Physical correspondence with UV-melting energetics, IS621 cryo-EM architecture and asymmetric *cis* folding.** **a**, Learned partial 12-mismatch indicator weights extracted without re-fitting versus experimental optical UV-melting $\Delta\Delta G^\circ_{37}$ penalties (Watkins & Sugimoto [18, 19]), elevating both wobbles (rG·dT, rU·dG) above all ten non-wobble lesions ($\rho = 0.87$–$0.92$) while full duplex-competition scoring resolves rG·dT $\gg$ rU·dG via dA:dT versus dG:dC substrate opening cost (Supplementary Table S4). **b**, Positional single-mismatch drops ($\Delta y$) and unpairedness weights across p1–p11 aligned to verified IS621 synaptic contacts (PDB: 8WT6, 8WT7 and 8WT8 [2, 21]). **c**, Matched-guide recombination yield across deciles of full-length 177-nt unfolding cost $\Delta G_{\text{open}}$, showing the 5–6.5 kcal/mol optimum (sage band) and high-occlusion trapping cliff above 8 kcal/mol (terracotta band). **d**, Left: isolated loop domain unfolding cost versus intact 177-nt unfolding cost revealing *cis* cross-loop sequestration exclusively in DBL (nt 109–177). Right: pre- versus post-Csy4 precursor cleavage folding (111-nt + 169-nt autonomous domains) contextualising the 2.64-fold boost under optimal 2-bp stem trimming [3].

### 2.4 Partial cross-loop physical transfer and dissection of the donor matched-guide residual gap

Because TBL and DBL share strand-exchange thermodynamics around identical CT cores yet occupy distinct structural pockets, we trained a 57-feature submodel restricted to position-agnostic thermodynamic invariants and evaluated zero-shot transfer and one-dimensional spline recalibration across opposite loops (Fig. 4a and Supplementary Table S6). Zero-shot rank correlation confirms shared substrate physics across both held-out splits ($\rho = 0.42$–$0.46$ target-to-donor; $\rho = 0.57$–$0.58$ donor-to-target; recalibrated $R^2 = 0.16$–$0.20$ and $0.37$–$0.41$). Because directional transfer remains higher from donor to target and falls short of loop-specific models, these results indicate partial physical transfer constrained by pocket architecture and possible reaction-balance differences.

Dissecting the sole regime where gradient-boosted trees modestly outperform ThermoSpan—matched donor guides (test $R^2 = 0.768$ versus $0.734$, $+0.033$ unrounded margin; Fig. 4b,c and Supplementary Table S6)—shows that permutation importance is dominated by local structural-sequence specificity at donor hand-shake position 7 (DBL p7 cytosine, importance $0.358$), core unpairedness ($0.093$) and position-1 thymidine ($0.060$), rather than unmodelled bulk duplex stability. Composition residual screening additionally uncovers a non-thermodynamic RNA motif deficit: four-adenosine tracts in the donor-binding loop (LDG rA4, $n = 52$) consistently underperform model expectations (mean residual $-0.268$), behaving distinctly from canonical four-uridine terminators (LDG rU4, $-0.173$) and four-cytosine tracts ($+0.180$).

![Figure 4](../figures/fig4.png)

**Fig. 4 | Partial cross-loop physical transfer and anatomy of the matched-donor tree residual.** **a**, Directional zero-shot Spearman rank correlation (top) and development-calibrated $R^2$ (bottom) across development, validation and held-out test sets using only 57 position-agnostic physical invariants. **b**, Split-scale Cleveland dot plot of the top ten 5-repeat tree permutation-importance drivers predicting matched-donor activity directly, dominated by DBL position-7 cytosine ($0.358$, reflecting strong cytosine depletion at the pre-strand-exchange G166·dC7 lock) and core-flanking unpairedness ($0.093$). **c**, Stratified ThermoSpan residuals for four-nucleotide RNA homopolymer tracts along DBL (top) alongside Pearson correlations showing bulk thermodynamic covariates are already exhausted (bottom).

### 2.5 Two-channel genome-wide *E. coli* off-target ranking and the 14-bp right-arm extension boundary

Because *E. coli* off-target insertions arise through both canonical target-loop (TBL) recognition and donor-loop (DBL) half-match recognition [8], we evaluated both channels independently across strictly outcome-blind CT-core genomic candidate pools in *E. coli* NZ_CP053602.1 (15,649 wild-type IS621 TBL sites, 149,738 programmed TBL sites and 180,792 DBL sites across eight constructs [1]; Table 2, Fig. 5a–d and Methods). Before final evaluation, we corrected an on-target masking bug where exact 14-bp matching skipped 7-bp right-target guides (7-bp RTG) but failed to exclude four intended on-target loci for 4-bp RTG constructs whose trailing bases matched native scaffolds; masking strictly by programmed arm length removed all leaked positives (Supplementary Note 1 and Supplementary Table S7).

On wild-type IS621, zero-shot 11-bp ThermoSpan achieves $0.850$ AUPRC ($0.797$ recall-adjusted, $0.992$ AUROC), recovering 47 of its top 50 hits as empirical insertions and nearly doubling BridgeEvaluator 11-mer ($0.459$, 25/50) while far outperforming 14-mer Levenshtein ($0.331$), mononucleotide scoring ($0.448$) and unfitted CRISPRoff ($0.353$; Fig. 5a and Table 2). An early rank-3 dip reflects one unedited p2 rU·dG site followed by 27 consecutive canonical repetitive extragenic palindromic (REP) p4 rG·dT insertions (29/30 precision), confirming authentic motif discrimination. Across the eight programmed constructs, 11-bp ThermoSpan leads macro-averaged precision ($0.277$ versus $0.117$ BridgeEvaluator and $0.165$ 14-mer Levenshtein; pooled $\Delta\text{AUPRC} = +0.088$, 95% CI $+0.043$ to $+0.164$) and decisively beats 14-mer Levenshtein across 4-bp RTG constructs (Table 2 and Extended Data Fig. 2a).

Testing a zero-fitted-parameter analytical extension over positions p12–14 scaled strictly by development right-arm slopes ($-0.381$ target / $-0.138$ donor $\eta$ per kcal/mol) reveals a sharp regime boundary by guide length (Fig. 5b–d). On 7-bp RTG constructs, 14-bp ThermoSpan more than doubles pooled TBL AUPRC ($0.151 \rightarrow 0.358$, $0.994$ AUROC), significantly outperforming 14-mer Levenshtein ($0.208$; 95% CI $+0.035$ to $+0.301$), and lifts DBL half-match AUPRC ($0.049 \rightarrow 0.079$ donor scale; $0.146$ target scale, matching 14-mer Levenshtein $0.142$). Conversely, applying 14-bp scoring to wild-type 4-bp RTG IS621 drops AUPRC from $0.850$ to $0.660$—below our $0.80$ accuracy threshold—because wild-type off-targets vary freely at unprogrammed distal bases 12–14. Thus, 11-bp scoring remains the safe default, while 14-bp scoring is exposed strictly as an opt-in mode for extended right arms.

Finally, testing zero-shot transfer to eight human endogenous chromosomal loci engineered with cationic enIS621 and split 280-nt precursors from Guo et al. [3] yields no positive correlation ($\rho = -0.69$ to $+0.14$), and OXA1L GUIDE-seq discrimination sits near chance (AUROC $0.57$–$0.66$; Extended Data Fig. 2c and Supplementary Table S7), defining mammalian chromatin and engineered scaffolds as out-of-regime boundaries.

**Table 2 | Outcome-blind *E. coli* NZ_CP053602.1 genome-wide off-target ranking across wild-type, 4-bp RTG, 7-bp RTG and donor half-match channels.**

| Genomic channel & subset | Pool size (in-pool / total pos.) | Method | Pooled AUPRC | Recall-adjusted AUPRC | Macro AUPRC | AUROC | Top-50 hits |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Wild-type TBL | 15,649 (162 / 173) | ThermoSpan 11-bp (default) | **0.850** | **0.797** | — | **0.992** | **47** |
| Wild-type TBL | 15,649 (162 / 173) | ThermoSpan 14-bp (opt-in) | 0.660 | 0.619 | — | 0.990 | 42 |
| Wild-type TBL | 15,649 (162 / 173) | BridgeEvaluator 11-mer | 0.459 | 0.430 | — | 0.991 | 25 |
| Wild-type TBL | 15,649 (162 / 173) | 14-mer Levenshtein | 0.331 | 0.310 | — | 0.980 | 28 |
| Wild-type TBL | 15,649 (162 / 173) | Mononucleotide baseline | 0.448 | 0.420 | — | 0.986 | 6 |
| Programmed 4-bp RTG TBL (4 constructs) | 74,869 (36 / 97) | ThermoSpan 11-bp (default) | 0.148 | 0.056 | 0.238 | 0.960 | **10** |
| Programmed 4-bp RTG TBL (4 constructs) | 74,869 (36 / 97) | ThermoSpan 14-bp (opt-in) | **0.195** | **0.073** | **0.242** | **0.964** | **10** |
| Programmed 4-bp RTG TBL (4 constructs) | 74,869 (36 / 97) | 14-mer Levenshtein | 0.095 | 0.036 | 0.105 | 0.921 | **10** |
| Programmed 4-bp RTG TBL (4 constructs) | 74,869 (36 / 97) | Mononucleotide baseline | 0.091 | 0.035 | 0.168 | 0.931 | 8 |
| Programmed 4-bp RTG TBL (4 constructs) | 74,869 (36 / 97) | BridgeEvaluator 11-mer | 0.044 | 0.017 | 0.083 | 0.891 | 6 |
| Programmed 7-bp RTG TBL (4 constructs) | 74,869 (29 / 63) | ThermoSpan 14-bp (opt-in) | **0.358** | **0.165** | **0.372** | **0.994** | **15** |
| Programmed 7-bp RTG TBL (4 constructs) | 74,869 (29 / 63) | 14-mer Levenshtein | 0.208 | 0.096 | 0.226 | 0.993 | 12 |
| Programmed 7-bp RTG TBL (4 constructs) | 74,869 (29 / 63) | ThermoSpan 11-bp (default) | 0.151 | 0.070 | 0.316 | 0.987 | 12 |
| Programmed 7-bp RTG TBL (4 constructs) | 74,869 (29 / 63) | Mononucleotide baseline | 0.093 | 0.043 | 0.230 | 0.981 | 7 |
| Programmed 7-bp RTG TBL (4 constructs) | 74,869 (29 / 63) | BridgeEvaluator 11-mer | 0.070 | 0.033 | 0.152 | 0.971 | 6 |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | ThermoSpan 14-bp target-scale (*post hoc*) | **0.146** | **0.047** | **0.240** | **0.919** | 11 |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | 14-mer Levenshtein | 0.142 | 0.046 | 0.214 | 0.911 | **16** |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | ThermoSpan 14-bp donor-scale | 0.079 | 0.026 | 0.135 | 0.906 | 10 |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | Mononucleotide baseline | 0.055 | 0.018 | — | 0.830 | 4 |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | ThermoSpan 11-bp (default) | 0.049 | 0.016 | 0.090 | 0.873 | 4 |
| Programmed all-8 DBL half-match | 180,792 (51 / 160) | BridgeEvaluator 11-mer | 0.051 | 0.017 | 0.076 | 0.835 | 4 |

*All genomic candidate pools apply outcome-blind CT-core and $\le 4$ mismatch predicates after removing intended programmed on-target sites by exact recognition length. Recall-adjusted AUPRC penalises uncaptured empirical sites outside the 4-mismatch filter window as rank $-\infty$; Macro AUPRC averages per-construct AUPRC across constructs; dashes denote the single wild-type locus without replicate constructs or uncomputed per-construct donor mononucleotide macro averages. ThermoSpan 14-bp target-scale represents a *post hoc* right-arm sensitivity check applying the target-arm slope ($-0.3811$ per kcal/mol) to the donor channel (not exposed by default in the CLI). Bold highlights the leading scorer per subset.*

![Figure 5](../figures/fig5.png)

**Fig. 5 | Two-channel *E. coli* genome-wide off-target precision and right-arm length boundaries.** **a**, Precision–recall curves across 15,649 wild-type IS621 genomic CT-core candidates (162 empirical off-targets), showing 11-bp ThermoSpan dominance alongside the 14-bp wild-type degradation drop below the 0.80 accuracy bar. **b**, Precision–recall profiles across programmed 4-bp RTG (left) and 7-bp RTG (right) constructs (36 and 29 in-pool positives) with inset pooled and macro-averaged per-construct AUPRC summaries, highlighting the zero-parameter 14-bp leap on 7-bp RTG constructs. **c**, Decomposed donor half-match channel precision–recall (left) and receiver operating characteristic (right) across 180,792 CT-core loci showing rescue under target-scaled 14-bp energetics. **d**, Paired bootstrap confidence margins contrasting 11-bp ThermoSpan against 11-mer Levenshtein and 14-bp ThermoSpan against 14-mer Levenshtein across subsets.

---

## 3. Discussion

Our analysis shows that IS621 bridge RNA insertion activity and off-target risk are governed by tractable equilibrium nucleic-acid physics once separated from experimental detection-floor censoring. Unlike Cas9 guide RNAs, where single-stranded DNA displacement focuses penalty primarily on seed-region pairing [14], IS621 must simultaneously unfold an embedded internal loop, outcompete intact double-stranded DNA across left and right recognition duplexes, and navigate a conformational hand-shake ratchet between positions 6 and 7 [2, 21]. Although BridgeRNADesigner and BridgeEvaluator target qualitative candidate filtering rather than quantitative efficiency regression, testing them as yield proxies reveals why native-fold structure fails to separate active from low-yield (< 10 CPM) matched guides: global RNA minimum free energy ignores whether base pairs occlude the recognition loops versus structural stems, and tree-alignment similarity to the native 177-nt IS621 scaffold favours basal self-occlusion in the target pocket. Remarkably, the observation that native-like TBL folding correlates inversely with target yield raises an evolutionary hypothesis: natural bacterial IS621 elements may maintain slight target-pocket self-occlusion to prevent lethal over-transposition in host genomes.

For practical prokaryotic genome rewriting [7], the strong single-mismatch advantage of ThermoSpan and its two-channel genomic scanner directly address the two primary engineering bottlenecks: eliminating inactive plasmid-verified designs (~5.3–5.9-fold yield enrichment in 20-candidate pools) and triaging single-mismatch and donor half-match hazards across bacterial chromosomes [8, 9]. While gut commensals such as *Bacteroides thetaiotaomicron* possess dense genomic single-mismatch candidate pools [7], we note explicitly that multi-phyla genomic off-target editing outcomes beyond *E. coli* have not yet been quantitatively benchmarked here due to the absence of pre-called coordinate tables alongside raw long-read datasets. Furthermore, comparing 4-bp RTG and 7-bp RTG *E. coli* designs establishes clear operational rules for bridge RNA architects: target-loop unfolding should sit inside the 5–6.5 kcal/mol optimum avoiding deep intramolecular traps above 8 kcal/mol, 11-bp scoring safely prevents distal mismatch leakage when scanning canonical 4-bp RTG systems, and extending right-arm base-pairing to 7 bp sharpens genomic specificity strongly enough to justify opt-in 14-bp scoring while requiring independent donor-channel checks against asymmetric DBL half-match insertions [8].

Our cross-loop and residual analyses also illuminate deeper mechanistic features of *trans*-dimeric bridge recombination [2]. Asymmetric *cis* cross-loop sequestration—present across roughly 6% of DBL constructs at > 1 kcal/mol yet practically absent in TBL—provides a physical rationale for why splitting heavily folded 280-nt mammalian precursors at internal Csy4 hairpins into 111-nt left and 169-nt right domains restores recombination in human cells [3]. Simultaneously, the non-trivial gap in cross-loop transfer (donor-to-target $\rho = 0.58$ versus target-to-donor $\rho = 0.42$) underscores two biological realities: TBL and DBL occupy distinct transposase pockets with unique unpaired bulges (such as DBL U159–U160), and overnight bacterial plasmid screens integrate reversible forward insertion and reverse excision products. Consequently, learned weights reflect net steady-state equilibrium efficiency rather than pre-cleavage binding rates alone, motivating time-resolved kinetic screens pairing matched insertion and excision constructs [21, 22]. Finally, local sequence-interaction anatomy isolates strong cytosine depletion at the donor hand-shake switch (p7, consistent with pre-strand-exchange G166·dC7 base-pair locking [1, 2]) and rare four-adenosine RNA tracts along LDG—distinct from intrinsic polymerase termination polyuridine tracts—as concrete non-duplex factors setting the ceiling of purely equilibrium models.

Several boundaries define the scope of this work. First, all evaluations here are retrospective analyses of curated experimental libraries rather than prospective oligonucleotide synthesis and in-cell editing benchmarks. Second, our model is scoped strictly to bent-complex IS621 insertion: IS621 excision is roughly 2,000-fold slower and adopts a linear X-shaped synaptic intermediate [21], while divergent IS110 systems use top-strand direct transfer [22], target DNA hairpins [23] or distinct mammalian scaffolds [3–6]. Third, target double-mismatch activity lies close to the sequencing noise floor and remains poorly predicted out-of-distribution, while donor single-mismatch evaluation relies on 21 validation and 27 test families. Fourth, unmodelled cellular parameters—including chromosomal macrodomain supercoiling [13], co-transcriptional folding kinetics and protein charge substitutions in engineered enIS621—explain why sequence-only bacterial energetics do not transfer zero-shot to human chromosomal loci [3]. Even with these boundaries, decomposing substrate thermodynamics with floor-aware single-index modelling furnishes an interpretable blueprint for rational bridge RNA design across emerging bacterial and eukaryotic recombinase families.

---

## 4. Methods

### 4.1 Library curation, raw replicate reconstruction and sequence-family partitioning

We curated pooled *E. coli* BL21(DE3) plasmid recombination data from Durrant et al. [1] (Supplementary Table 3 of ref. [1]), comprising 17,400 target-loop (Target × TBL) and 20,937 donor-loop (Donor × DBL) barcoded constructs paired around an invariant central CT dinucleotide core after excluding 656 cross-split multi-mismatch negative-control target entries from 18,056 raw target rows so that zero substrate, guide or barcode sequences spanned partitions (1,610 separate core-dinucleotide mutants were excluded as a distinct regime; Supplementary Note 1). Activity was quantified as $\log_{10}(\text{CPM} + 1)$ using the sequencing floor reported for each assay.

To establish empirical biological repeatability across both screens where published supplementary tables reported only aggregated donor counts, we downloaded raw Illumina paired-end sequencing reads from NCBI BioProject PRJNA1013328 (reconstructing donor development UMI counts specifically from run SRR25921750, with SRR25921751–SRR25921754 covering companion screen runs) and implemented an exact streaming UMI parser anchored on the 12-nt RDG motif 5′-AGTGAAACCAAC-3′ (matching 17,333,107 of 38,124,587 read pairs in SRR25921750 and resolving 1,647,414 unique molecular identifiers across 10,603 of 10,603 development donor pairs; Pearson $r = 0.9597$ against published totals). Independent target development replicate counts were verified directly from processed raw read-2 files ($r = 0.9774$). From replicate pairs we computed pairwise inter-replicate $R^2$ ($r_{12}^2$) and two-replicate Spearman–Brown ceiling reliability $R_{\text{SB}}^2 = 2r_{12}/(1+r_{12})$ within matched, single-mismatch and double-mismatch strata (Supplementary Table S1).

To prevent data leakage via shared target substrates, bridge RNA guides or barcodes, all target and donor pairs up to two mismatches were grouped via breadth-first search over shared 11-bp recognition contexts into connected-component families (3,016 target families; 5,150 donor families) and split approximately 50%/25%/25% into strictly disjoint development (9,016 target; 10,603 donor), validation (4,190 target; 4,117 donor) and test (4,194 target; 6,217 donor) cohorts. All 1,080 donor double-mismatch constructs fell into four indivisible connected backbone components assigned strictly between development and test splits (leaving zero donor double-mismatch sequences in validation).

### 4.2 Dual-strand thermodynamic feature extraction

Every construct was encoded as a 299-column vector across four mechanistic energy blocks with zero empirical outcome access:

1. **Intramolecular bridge RNA and DNA unfolding (26 features).** Using ViennaRNA v2.6 [24] with Turner2004 RNA and Mathews2004 parameters [25] at 37 °C, we folded full-length 177-nt TBL/DBL RNA transcripts and computed minimum free energy, Boltzmann ensemble diversity, four constrained loop-opening energies ($\Delta G_{\text{open}} = \Delta G_{\text{constrained}} - \Delta G_{\text{unconstrained}}$ forcing both arms, left arm, right arm or hand-shake bases unpaired), five loop unpaired-probability ($p_{\text{unp}}$) summaries, four scaffold/inter-loop pairing probabilities, nine position-resolved $p_{\text{unp}}$ values across non-core positions p1–p7 and p10–p11, and self-folding minimum and ensemble free energies of the 31-bp embedded DNA substrate.
2. **Competitive dual-strand heteroduplex stacking (109 features).** Across left (LTG/LDG, 9 bp spanning p1–p9, core-inclusive) and right (RTG/RDG, 4 bp spanning p8–p11, core-inclusive) duplex arms, we evaluated exact nearest-neighbour RNA–DNA heteroduplex free energies ($\Delta G^\circ_{37}$ in 5′-RNA-3′ / 3′-DNA-5′ orientation) using Sugimoto et al. [17] parameters alongside competitive dsDNA duplex stability from SantaLucia and Hicks [20] (four arm-total $\Delta G$ covariates) plus 105 matched dinucleotide step indicators across the seven contiguous non-core helical steps (15 non-reference dinucleotide states per step, omitting TT as the reference state).
3. **Nonlinear unfolding–hybridisation competition (5 features).** We constructed five explicit energy-coupling covariates: $\Delta G_{\text{open}}^2$, $\Delta G_{\text{RNA:DNA}}^2$, cross-product $\Delta G_{\text{open}} \cdot \Delta G_{\text{RNA:DNA}}$, and hinge penalties $\max(0, \Delta G_{\text{open}} - 5)$ and $\max(0, \Delta G_{\text{open}} - 8)$ in kcal/mol to represent kinetic saturation traps.
4. **Positional identity and strand-exact mismatch chemistry (159 features).** Across the nine non-core recognition positions p1–p7 and p10–p11, we encoded 45 retained indicators (inherited top-strand transition, purine–pyrimidine and A/C/G DNA base indicators with T as reference per position; omitting the nine binary mismatch flags used in the 54-feature mononucleotide baseline), 108 position-resolved 12-state RNA–DNA mismatch indicators (9 positions × 12 pairings), and 6 local context scalars (flanking 5′, 3′ and dual-flanking GC fraction, local 3-bp DNA duplex stability, core-adjacent indicator and arm-distal-end indicator). Twelve sequence-composition and homopolymer controls (mean guide GC fraction, four-nucleotide homopolymer indicators and wild-type Hamming distance) were generated strictly for control-drift checks.

### 4.3 Hierarchical regularised single-index regression

We modelled expected log-activity $\hat{y}_i = \bar{y} + s_y\,g(\eta_i)$ from the standardised linear energetic index $\eta_i$ (normalised from $\mathbf{x}_i^\top \boldsymbol{\beta}$) using a smooth floor-saturating truncated-power cubic-spline link $g(\cdot)$ expanded in 13 polynomial and truncated-cubic basis functions across nine development quantile knots ($\kappa_1,\dots,\kappa_9$) with $C^1$ linear tail extrapolation beyond $[\kappa_1 - 0.15, \kappa_9 + 0.15]$ on standardised activity $\tilde{y}_i = (y_i - \bar{y}) / s_y$. Parameters $(\boldsymbol{\beta}, \mathbf{c})$ were fitted jointly on standardised predictors by minimising the penalised squared loss

$$\mathcal{L}(\boldsymbol{\beta}, \mathbf{c}) = \frac{1}{N} \sum_{i=1}^{N} \bigl(\tilde{y}_i - g(\eta_i; \mathbf{c})\bigr)^2 + \lambda_{\text{core}} \|\boldsymbol{\beta}_{\text{core}}\|_2^2 + \lambda_{\text{sparse}} \|\boldsymbol{\beta}_{\text{sparse}}\|_2^2 + \lambda_{\text{spline}} \|\mathbf{c}_{\text{nl}}\|_2^2$$

where hierarchical two-tier ridge penalties distinguish 86 dense core biophysical/positional parameters ($\lambda_{\text{core}}$) from 213 sparse dinucleotide and position-by-mismatch interaction weights ($\lambda_{\text{sparse}}$), and $\lambda_{\text{spline}} = 10^{-4}$ regularises the 12 non-intercept column-standardised truncated-power cubic spline basis terms $\mathbf{c}_{\text{nl}}$. Regularisation hyperparameters were selected strictly across absolute penalty grids $\lambda_{\text{core}} \in \{10^{-3}, 10^{-2}, 10^{-1}\}$ and $\lambda_{\text{sparse}} \in \{0.03, 0.3, 1, 5\}$ by nested 3-fold family-grouped cross-validation inside each training fold (yielding selected $\lambda_{\text{core}} = 0.001$ target, $0.01$ donor, and $\lambda_{\text{sparse}} = 0.03$ both). Exact second-order unclipped-Hessian Newton optimisation with symmetric Cholesky factorisation (falling back to Gauss–Newton positive-definite regularisation when needed) converged deterministically in 4–38 iterations across all folds. Crucially, the 54-feature mononucleotide baseline comparator was fitted with the identical truncated-power spline-link solver at fixed $\lambda_{\text{core}} = 10^{-4}$. All final parameters were held fixed after development calibration and evaluated once without modification on the held-out validation and test splits.

### 4.4 External baselines, gradient-boosted trees and statistical inference

To benchmark against prior methods, we evaluated: (i) BridgeRNADesigner [1] five binary sequence rule indicators; (ii) a structural comparator built from BridgeEvaluator [7, 12] (augmenting its RNAforester structural similarity to native 177-nt IS621 TBL/DBL and leading 11-mer Levenshtein distance with the global RNA minimum free energy computed internally solely to generate dot-bracket trees); (iii) an unfitted three-term CRISPRoff-adapted free energy [14] combining ViennaRNA $\Delta G_{\text{open}}$, Sugimoto/Watkins [17–19] RNA–DNA mismatch duplex penalties and SantaLucia [20] dsDNA melting energy, plus three-scalar linear and spline recalibrations; and (iv) family-grouped histogram gradient-boosted regression trees (scikit-learn, up to 455 features combining sequence one-hot vectors, biophysical terms and sequence controls). Uncertainty was quantified via 1,000 family-clustered bootstrap resamples over independent sequence families. Retrospective wet-lab selection simulated 1,000 draws of 20 random matched guides per screen, measuring linear CPM fold enrichment and low-yield inactive fraction (< 10 CPM, distinct from the > 1 CPM minimal-detection rate) for top-1 and top-3 selections. Cross-loop transfer trained models exclusively on 57 position-agnostic physical invariants (minimum free energy, $\Delta G_{\text{open}}$, heteroduplex and mismatch sums) and transferred zero-shot or through a one-dimensional development-calibrated spline across opposite loops.

### 4.5 Mechanistic validation, *cis* domain folding and genome-wide off-target scanning

Model-derived effective linear mismatch weights (summing zero global mismatch weights and the nine position-averaged mismatch, top-strand transition and purine–pyrimidine indicators across non-core positions p1–p7 and p10–p11) were tested for monotonicity against optical UV-melting $\Delta\Delta G^\circ_{37}$ destabilisation tables from Sugimoto et al. [18] and combined Watkins/Sugimoto references [19] using exact two-sided 10,000-permutation Spearman rank tests without refitting. Structural coordinates and contact residues were mapped directly from PDB entries 8WT6, 8WT7 and 8WT8 [2, 21]. Intramolecular *cis* sequestration was computed across 600 sampled unique guides per screen as $\Delta\Delta G_{\text{cis}} = \Delta G_{\text{open}}(\text{177-nt}) - \Delta G_{\text{open}}(\text{isolated})$, comparing isolated TBL (nt 34–98, 65 nt) and DBL (nt 109–177, 69 nt) domains; 280-nt and post-Csy4 cleaved (111-nt + 169-nt) human scaffolds plus stem-trimming ratios were re-folded from Guo et al. [3] (MOESM6 and MOESM11). Tree drivers on matched donor guides were dissected via 5-repeat permutation importance on matched-donor activity directly and strand-specific 4-nt homopolymer residual stratification.

For genome-wide *E. coli* evaluation (RefSeq NZ_CP053602.1, 4.56 Mb), we executed strictly outcome-blind enumeration across all forward and reverse-complement genomic 31-mers matching central dinucleotide CT within Hamming distance $\le 4$ on independent TBL (15,649 wild-type loci; 149,738 pooled programmed loci across eight constructs [1]) and DBL (180,792 half-match loci) channels. Intended programmed target loci were excluded strictly by designed right-arm complementarity (11 bp for 4-bp RTG; 14 bp for 7-bp RTG). Alongside in-pool AUPRC, AUROC and top-20/top-50 hits, we report total-recall-adjusted AUPRC penalising any empirical insertion outside the 4-mismatch filter window at score $-\infty$. To test longer right-arm complementarity without fitting genomic data, an analytical p12–14 extension added $\Delta\eta_{\text{p12–14}} = \alpha_{\text{arm}} (\Delta G_{\text{RNA:DNA, p12–14}} - \Delta G_{\text{DNA:DNA, p12–14}})$ computed from Sugimoto/Watkins minus SantaLucia energies under a continuous-helix DBL p12–14 approximation (omitting the native U159–U160 bulge between p12 and p13 and the native G161·dT wobble at p12) multiplied strictly by fixed development right-arm linear slopes ($-0.3811$ target / $-0.1376$ donor $\eta$ per kcal/mol); applying the target-arm slope to the donor half-match channel (Table 2) served as a *post hoc* right-arm sensitivity check (not exposed by default in the CLI). Endogenous mammalian loci ($n = 8$) and OXA1L GUIDE-seq libraries from Guo et al. [3] were scored using fixed development weights with 177-nt scaffold homology proxies. Fixed model weights and both 11-bp and opt-in 14-bp two-channel genomic scanning routines are distributed in the standalone ThermoSpan Python package (466 lines; verified to $< 10^{-8}$ numerical agreement against the development Go reference).

---

## Code and Data Availability

All analysis scripts, fixed biophysical weights, plotting pipelines, donor UMI reconstruction code and the `thermospan` v1.0.0 Python package (`numpy` and `ViennaRNA` dependencies only; installable via `pip install .` with CLI entrypoint `thermospan`) are openly available at `https://github.com/ojr-projects/thermospan`. Public experimental data analysed in this study are available from Durrant et al. [1] (Nature supplementary tables and NCBI BioProject `PRJNA1013328`, runs `SRR25921750`–`SRR25921754`; *E. coli* reference `NZ_CP053602.1`), Hiraizumi et al. [2] (PDB: 8WT6, 8WT7 and 8WT8), and Guo et al. [3] (Nature Communications supplementary tables `MOESM5`, `MOESM6`, `MOESM11`).

**AI-assisted development and author responsibility:** Statistical prototyping, pipeline implementation, and manuscript drafting were performed with Gemini Neon; independent read-only code and statistical audits were performed by Claude Fable 5.2; and publication figures, deterministic plotting scripts, and PDF typesetting were produced with Claude Opus 5.5, with automated mathematical audit checks assisted by Gemini 4 Carbon, all under the direction of Oliver J. Rimington, who designed the study, reviewed all analyses and code, and takes full responsibility for the content of this manuscript.

---

## References

[1] Durrant, M. G. et al. (2024). Bridge RNAs direct programmable recombination of target and donor DNA. *Nature* **630**(8018), 984–993. https://doi.org/10.1038/s41586-024-07552-4

[2] Hiraizumi, M. et al. (2024). Structural mechanism of bridge RNA-guided recombination. *Nature* **630**(8018), 994–1002. https://doi.org/10.1038/s41586-024-07570-2

[3] Guo, J. et al. (2026). Optimization of IS621 recombinase/bridge RNA-directed recombination for precise insertion of large DNA fragments in human cells. *Nature Communications* **17**, 7234. https://doi.org/10.1038/s41467-026-74164-z

[4] Perry, N. T. et al. (2026). Megabase-scale human genome rearrangement with programmable bridge recombinases. *Science* **391**, eadz0276. https://doi.org/10.1126/science.adz0276

[5] Pelea, O. et al. (2026). Programmable genome editing in human cells using RNA-guided bridge recombinases. *Science* **391**, eadz1884. https://doi.org/10.1126/science.adz1884

[6] Gao, R. et al. (2026). Engineering RNA-guided bridge recombinases for precise large-scale genome editing. *Trends in Biotechnology*. https://doi.org/10.1016/j.tibtech.2026.07.025

[7] Patel, J. et al. (2026). Bridge recombinase enables versatile rewriting of bacterial genomes. *bioRxiv*. https://doi.org/10.64898/2026.04.29.721476

[8] Xie, B. et al. (2026). Half-match recombination drives bridge RNA-guided excision and off-target insertion. *bioRxiv*. https://doi.org/10.64898/2026.08.31.748434

[9] Hu, K., Xie, B., Yang, H. & Rubin, B. E. (2026). Canonically minimal RNA-guided insertion sequences expand into large elements that disseminate antimicrobial resistance. *bioRxiv*. https://doi.org/10.64898/2026.08.14.744561

[10] Sun, G. et al. (2026). Systematic mapping of the prokaryotic noncoding sequence space with a genomic language model. *bioRxiv*. https://doi.org/10.64898/2026.10.21.760802

[11] Ali Agha, A. S. A. et al. (2026). Programmable RNA-guided DNA recombination: mechanisms, engineering, and applications. *Biomedicines* **14**(9), 2008. https://doi.org/10.3390/biomedicines14092008

[12] Höchsmann, M., Töller, T., Giegerich, R. & Kurtz, S. (2003). Local similarity in RNA secondary structures. *Proceedings of the IEEE Computer Society Bioinformatics Conference (CSB 2003)*, 159–168. https://doi.org/10.1109/CSB.2003.1227339

[13] Farasat, I. & Salis, H. M. (2016). A biophysical model of CRISPR/Cas9 activity for rational design of genome editing and gene regulation. *PLoS Computational Biology* **12**(1), e1004724. https://doi.org/10.1371/journal.pcbi.1004724

[14] Alkan, F., Wenzel, A., Anthon, C., Havgaard, J. H. & Gorodkin, J. (2018). CRISPR-Cas9 off-targeting assessment with nucleic acid duplex energy parameters. *Genome Biology* **19**, 177. https://doi.org/10.1186/s13059-018-1534-x

[15] Zhang, D. et al. (2019). Unified energetics analysis unravels SpCas9 cleavage activity for optimal gRNA design. *Proceedings of the National Academy of Sciences of the United States of America* **116**(18), 8693–8698. https://doi.org/10.1073/pnas.1820523116

[16] Xiang, X. et al. (2021). Enhancing CRISPR-Cas9 gRNA efficiency prediction by data integration and deep learning. *Nature Communications* **12**, 3238. https://doi.org/10.1038/s41467-021-23576-0

[17] Sugimoto, N. et al. (1995). Thermodynamic parameters to predict stability of RNA/DNA hybrid duplexes. *Biochemistry* **34**(35), 11211–11216. https://doi.org/10.1021/bi00035a029

[18] Sugimoto, N., Nakano, M. & Nakano, S. (2000). Thermodynamics–structure relationship of single mismatches in RNA/DNA duplexes. *Biochemistry* **39**(37), 11270–11281. https://doi.org/10.1021/bi000819p

[19] Watkins, N. E. Jr., Kennelly, W. J., Tsay, M. J., Tuin, A., Swenson, L., Lee, H.-R., Morosyuk, S., Hicks, D. A. & SantaLucia, J. Jr. (2011). Thermodynamic contributions of single internal rA·dA, rC·dC, rG·dG and rU·dT mismatches in RNA/DNA duplexes. *Nucleic Acids Research* **39**(5), 1894–1902. https://doi.org/10.1093/nar/gkq905

[20] SantaLucia, J. Jr. & Hicks, D. (2004). The thermodynamics of DNA structural motifs. *Annual Review of Biophysics and Biomolecular Structure* **33**, 415–440. https://doi.org/10.1146/annurev.biophys.32.110601.141800

[21] Hiraizumi, M. et al. (2026). Structural mechanism governing the directionality of bridge recombination. *Nature* **658**(8134), 269–278. https://doi.org/10.1038/s41586-026-10903-y

[22] Sun, X. et al. (2026). IS110 transposon utilizes two mechanistically distinct RNA-guided transposition pathways. *Molecular Cell* **86**(14), 2692–2702.e6. https://doi.org/10.1016/j.molcel.2026.05.009

[23] Na, X. et al. (2026). A sequence–structure dual-match logic enables target recognition fidelity by an IS110 transposon. *bioRxiv*. https://doi.org/10.64898/2026.03.19.712850

[24] Lorenz, R. et al. (2011). ViennaRNA Package 2.0. *Algorithms for Molecular Biology* **6**, 26. https://doi.org/10.1186/1748-7188-6-26

[25] Mathews, D. H., Disney, M. D., Childs, J. L., Schroeder, S. J., Zuker, M. & Turner, D. H. (2004). Incorporating chemical modification constraints into a dynamic programming algorithm for prediction of RNA secondary structure. *Proceedings of the National Academy of Sciences of the United States of America* **101**(19), 7287–7292. https://doi.org/10.1073/pnas.0401799101

---

## Extended Data

![Extended Data Figure 1](../figures/edfig1.png)

**Extended Data Fig. 1 | Reconstructed donor replicate quality control, split covariate stability and family-subsampled stability diagnostics.** **a**, Agreement between donor development oligo counts reconstructed from raw PRJNA1013328 (run SRR25921750) paired-end UMI reads and published aggregate totals across all 10,603 sequences ($r = 0.960$), paired with pairwise inter-replicate $R^2$ noise floors ($r_{12}^2$) and two-replicate Spearman–Brown ceilings. **b**, Covariate shape shifts (standardised mean differences and Kolmogorov–Smirnov statistics) comparing development distributions against independent validation and test splits across thermodynamic blocks. **c**, Sensitivity of evaluation margins across 10 half-sample refitted folds and 500 matched-size family resamples (100 confidence-interval resamples) alongside single-mismatch family count trajectories.

![Extended Data Figure 2](../figures/edfig2.png)

**Extended Data Fig. 2 | Per-construct *E. coli* off-target precision, stem trimming and human chromosomal transfer boundaries.** **a**, Construct-by-construct AUPRC heatmap across all eight programmed *E. coli* constructs comparing 11-bp and zero-parameter 14-bp ThermoSpan against sequence and structural baselines (left), paired with all-eight pooled and macro-averaged precision before and after correcting intended on-target masking by true recognition arm length (right). **b**, Published stem-trimming activity fold changes (Guo et al. [3]) relative to wild type. **c**, Spearman rank correlation matrix across eight human chromosomal loci comparing ThermoSpan and mononucleotide predictions across assay A1 (82-bp donor, Guo et al. Fig. 2d) and assay A2 (2.3-kb plasmid donor, Guo et al. Fig. 2f), alongside OXA1L GUIDE-seq AUROC versus no-guide controls (Guo et al. [3]).

---

## Supplementary Material

### Supplementary Note 1 | Negative results, methodological refinements and transfer boundaries

1. **Sequence-family exclusion of multi-mismatch controls:** During curation of the raw 18,056-entry target plasmid library [1], 656 negative-control constructs carrying nine mismatches shared guide sequences or barcodes spanning candidate connected components and were excluded before partitioning, yielding 17,400 clean target pairs across 3,016 families with zero substrate, guide or barcode overlap across splits. Four indivisible multi-mutant backbone clusters in the donor screen encompass all 1,080 double-mismatch variants; assigning these intact components exclusively between development ($n = 432$) and test ($n = 648$) leaves zero double-mismatch donor sequences in the validation cohort. Dinucleotide-core mutants ($n = 1,610$) lie outside fixed CT-core scope.
2. **Donor replicate reconstruction from raw sequencing reads:** Published supplementary tables for the donor library lacked replicate-level counts. Re-mapping 38,124,587 read pairs from run SRR25921750 via the exact 12-nt RDG anchor 5′-AGTGAAACCAAC-3′ yielded 17,333,107 matched pairs and 1,647,414 unique UMIs, recovering 100% of the 10,603 development donor pairs at high concordance ($r = 0.9597$, $\rho = 0.8687$). Replicates establish biological noise ceilings cleanly independent of model fitting.
3. **Correction of intended on-target masking in programmed *E. coli* scans:** In an initial genome-wide evaluation across eight programmed constructs, masking intended on-target sites via exact 14-bp identity successfully excluded 7-bp RTG targets but failed to mask the four 4-bp RTG targets because their unprogrammed distal positions 12–14 match the native scaffold triplet, leaving four intended on-target integrations (51%–89% of empirical reads) scored as apparent false positives. Updating the exclusion mask to programmed arm length (11 bp for 4-bp RTG, 14 bp for 7-bp RTG) eliminated all leaked rows and raised pooled 11-bp TBL AUPRC from 0.129 to 0.143 (macro AUPRC from 0.245 to 0.277); both pre- and post-correction tables appear in Supplementary Table S7.
4. **Opt-in boundary of the analytical 14-bp extension:** Although zero-parameter p12–14 thermodynamic extension doubles 7-bp RTG TBL precision ($0.151 \rightarrow 0.358$ AUPRC) and lifts donor half-match accuracy ($0.049 \rightarrow 0.079$), applying it to wild-type IS621 reduces AUPRC from 0.850 to 0.660 (below the 0.80 adoption bar) because native genomic REP insertions fluctuate at unprogrammed distal bases 12–14. Thus, 11-bp scoring remains the safe default, while 14-bp scoring is exposed as an opt-in mode.
5. **Target double-mismatch generalisation and absence of pairwise mismatch epistasis:** While spline-link regularisation prevents severe negative tree extrapolation on target double mismatches ($-0.448$ GBDT test), ThermoSpan still degrades on target double mismatches out-of-distribution ($-0.071$ test versus $+0.043$ mononucleotide), reflecting weak biological reliability near the sequencing floor ($r_{12}^2 = 0.172$) and unmodelled double-lesion cooperativity. Earlier development diagnostics confirmed that apparent pairwise mismatch epistasis under ordinary linear regression disappears entirely once floor censoring is modelled with the smooth spline link (zero Benjamini–Hochberg significant pairs across 36 pairs).
6. **Monotonicity, control stability and donor matched-guide homopolymer deficit:** Unconstrained spline fitting yields strictly monotone positive donor slopes (100.0%, minimum derivative $+0.0026$) and nearly monotone target slopes (70.3% positive, minimum derivative $-0.0038$ across the saturated zero-floor tail). Adding 12 sequence-composition and homopolymer controls leaves validation and test matched-guide accuracy virtually invariant ($|\Delta R^2| < 0.001$). Dissecting the small tree advantage on matched donor guides ($+0.033$ unrounded test margin) points to cytosine specificity at DBL p7 (HSG) and a distinct four-adenosine RNA deficit (LDG rA4, mean residual $-0.268$, $n = 52$) that differs from intrinsic four-uridine tracts ($-0.173$, $n = 13$).
7. **Human enIS621 transfer limits and bacterial multi-phyla off-target gaps:** Bacterial plasmid parameters do not transfer zero-shot to eight human endogenous loci engineered with cationic enIS621 and split 280-nt precursors ($\rho = -0.690$ to $+0.143$): approximations substituting 177-nt scaffolds for 280-nt precursors, engineered protein mutations (A119R/H138R/V293Q) and mammalian chromatin access all depart from bacterial training assumptions, and Guo et al. [3] noted that OXA1L GUIDE-seq lacked motif enrichment above background while non-UMI UDiTaS failed orthogonal ddPCR validation. Multi-phyla bacterial editing profiles from Patel et al. [7] provide raw Nanopore reads rather than pre-called off-target coordinate lists and therefore await unified read-mapping pipelines before prospective cross-species scoring.

---

### Supplementary Tables

**Supplementary Table S1 | Dataset partitioning, replicate reliability ceilings and zero-floor censoring across cohorts.**

| Screen & partition | Oligos ($N$) | Families | Matched ($N$) | Single-mismatch ($N$) | Double-mismatch ($N$) | Zero-floor matched (%) | Zero-floor 1-mm (%) | Inter-replicate $r_{12}^2$ (matched / 1-mm) | Two-rep ceiling $R_{\text{SB}}^2$ (matched / 1-mm) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Target development | 9,016 | 1,531 | 3,260 | 4,598 | 930 | 0.4 | 2.1 | 0.771 / 0.416 | 0.935 / 0.784 |
| Target validation | 4,190 | 751 | 1,554 | 2,146 | 420 | — | — | — | — |
| Target test | 4,194 | 734 | 1,550 | 2,148 | 450 | — | — | — | — |
| Donor development | 10,603 | 2,533 | 4,202 | 5,940 | 432 | 13.8 | 31.9 | 0.688 / 0.398 | 0.907 / 0.774 |
| Donor validation | 4,117 | 1,285 | 1,844 | 2,267 | 0 | — | — | — | — |
| Donor test | 6,217 | 1,332 | 2,422 | 3,132 | 648 | — | — | — | — |
| Core-mutant screen | 1,610 | 46 | — | — | — | — | — | — | — |

*Small counts of multi-mismatch negative-control entries ($> 2$ mismatches: 228 target development, 70 validation, 46 test; 29 donor development, 6 validation, 15 test) are included in total $N$ per partition. Overall zero-floor censoring across all development pairs is 1.5% for target and 26.0% for donor. Development donor double-mismatch reliability reaches pairwise inter-replicate $r_{12}^2 = 0.363$ and $R_{\text{SB}}^2 = 0.752$ ($62.0\%$ zero floor); target double-mismatch reaches $r_{12}^2 = 0.172$ ($2.4\%$ zero floor).*

**Supplementary Table S2 | Development cross-validation model ablations, field comparators and retrospective wet-lab top-candidate selection.**

| Screen | Model / feature block | Columns | All ($R^2$) | Matched ($R^2$) | Single-mismatch ($R^2$) | Matched Spearman $\rho$ | Top-10% fold CPM | Top-1/20 fold CPM | Top-10% dead (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Target | ThermoSpan (4-block biophysical) | 299 | **0.742** | **0.661** | **0.389** | **0.815** | **5.69** | **5.85** | **3.4** |
| Target | ThermoSpan + 12 sequence controls | 311 | 0.741 | 0.660 | 0.381 | 0.814 | — | — | — |
| Target | Mononucleotide + unfolding + heteroduplex | 163 | 0.703 | 0.588 | 0.375 | 0.761 | — | — | — |
| Target | Mononucleotide + unfolding | 80 | 0.643 | 0.514 | 0.199 | 0.712 | — | — | — |
| Target | Mononucleotide + mismatch chemistry | 159 | 0.612 | 0.423 | 0.305 | 0.640 | — | — | — |
| Target | Mononucleotide spline baseline | 54 | 0.599 | 0.422 | 0.208 | 0.639 | 4.41 | 4.22 | 9.8 |
| Target | Mononucleotide + BridgeEvaluator | 56 | 0.282 | 0.161 | −0.615 | 0.644 | 4.64 | 4.30 | 11.0 |
| Target | Mononucleotide + BridgeEvaluator (within-matched) | 56 | — | 0.468 | — | 0.682 | — | — | — |
| Target | CRISPRoff 3-term spline (all / within-matched) | 3 | 0.198 | −0.067 / 0.193 | −0.672 | 0.410 / 0.419 | 2.93 | 3.12 | 19.3 |
| Target | Unfitted CRISPRoff energy | 1 | — | — | — | 0.296 | 2.31 | 2.62 | 22.4 |
| Target | BridgeEvaluator structural ridge / within-matched | 2 | 0.002 | −0.449 / 0.006 | −0.688 | 0.074 / 0.085 | 0.44 | 0.38 | 64.7 |
| Donor | ThermoSpan (4-block biophysical) | 299 | 0.689 | 0.689 | 0.379 | 0.807 | **5.03** | **5.30** | **1.2** |
| Donor | ThermoSpan + 12 sequence controls | 311 | **0.697** | **0.697** | **0.394** | **0.811** | — | — | — |
| Donor | Mononucleotide + unfolding + heteroduplex | 163 | 0.627 | 0.619 | 0.273 | 0.763 | — | — | — |
| Donor | Mononucleotide + unfolding | 80 | 0.620 | 0.601 | 0.285 | 0.749 | — | — | — |
| Donor | Mononucleotide + mismatch chemistry | 159 | 0.557 | 0.487 | 0.280 | 0.667 | — | — | — |
| Donor | Mononucleotide spline baseline | 54 | 0.546 | 0.489 | 0.228 | 0.669 | 3.80 | 3.93 | 8.1 |
| Donor | Mononucleotide + BridgeEvaluator | 56 | 0.376 | 0.423 | −0.133 | 0.698 | 4.46 | 4.50 | 5.2 |
| Donor | Mononucleotide + BridgeEvaluator (within-matched) | 56 | — | 0.508 | — | 0.713 | — | — | — |
| Donor | CRISPRoff 3-term spline (all / within-matched) | 3 | 0.059 | −0.147 / 0.086 | −0.362 | 0.192 / 0.235 | 1.24 | 1.09 | 41.4 |
| Donor | Unfitted CRISPRoff energy | 1 | — | — | — | 0.046 | 0.50 | 0.51 | 57.6 |
| Donor | BridgeEvaluator structural ridge / within-matched | 2 | 0.017 | −0.206 / 0.060 | −0.362 | 0.221 / 0.233 | 1.55 | 1.62 | 39.8 |

*Wet-lab baseline random selection yields 64.86 mean CPM (7.95 median CPM; 53.5% inactive < 10 CPM) for matched target guides and 99.23 mean CPM (6.60 median CPM; 54.2% inactive < 10 CPM) for matched donor guides. On the BridgeEvaluator structural ridge / within-matched rows, the four $R^2$ and Spearman $\rho$ metrics report the 2-column Ridge regression fit (RNAforester structural similarity plus RNAfold minimum free energy), whereas the rightmost three wet-lab top-decile/top-20 selection columns evaluate the unregularised zero-shot RNAforester structural similarity ranking directly (where target structural similarity correlates negatively with matched yield, accounting for the 0.38-fold selection and 64.7% low-yield rate despite a positive Ridge sign). Additionally, the CRISPRoff 3-term spline comparator expands its three free-energy inputs into 21 truncated-power spline basis columns.*

**Supplementary Table S3 | Family-clustered bootstrap margins, nonlinear leave-one-block-out ablations and covariate shape shifts across splits.**

| Analysis / endpoint | Screen & stratum | Cohort | Point $\Delta R^2$ | 95% confidence interval | Notes |
| :--- | :--- | :--- | :---: | :---: | :--- |
| ThermoSpan minus mononucleotide | Target matched | Validation / Test | $+0.194$ / $+0.213$ | $[+0.159, +0.233]$ / $[+0.177, +0.251]$ | 1,000 family clusters |
| ThermoSpan minus mononucleotide | Donor matched | Validation / Test | $+0.194$ / $+0.161$ | $[+0.157, +0.243]$ / $[+0.109, +0.207]$ | 1,000 family clusters |
| ThermoSpan minus mononucleotide | Target single-mismatch | Validation / Test | $+0.116$ / $+0.206$ | $[+0.032, +0.204]$ / $[+0.121, +0.301]$ | 1,000 family clusters |
| ThermoSpan minus mononucleotide | Donor single-mismatch | Validation / Test | $+0.149$ / $+0.260$ | $[+0.062, +0.211]$ / $[+0.177, +0.326]$ | 21 val / 27 test families |
| ThermoSpan minus GBDT | Target single-mismatch | Validation / Test | $+0.086$ / $+0.103$ | $[+0.010, +0.154]$ / $[+0.039, +0.169]$ | — |
| ThermoSpan minus GBDT | Donor single-mismatch | Validation / Test | $+0.105$ / $+0.114$ | $[-0.039, +0.240]$ / $[+0.039, +0.160]$ | Test strictly positive |
| ThermoSpan minus GBDT | Target all | Validation / Test | $+0.018$ / $+0.018$ | $[+0.003, +0.032]$ / $[+0.004, +0.033]$ | Control drift $\le 0.001$ |
| Nonlinear block (LOBO, 299 vs 294) | Target matched / 1-mm | Development | $+0.009$ / $+0.019$ | $[+0.004, +0.014]$ / $[+0.002, +0.039]$ | Five quadratic/hinge terms |
| Nonlinear block (LOBO, 299 vs 294) | Donor all / matched | Development | $+0.002$ / $+0.004$ | $[+0.0002, +0.005]$ / $[+0.001, +0.007]$ | Five quadratic/hinge terms |
| Max covariate shift vs development | Target val. (MFE / MFE) | Validation | SMD $+0.146$ | KS $0.081$ | Mild shift across splits |
| Max covariate shift vs development | Target test ($\Delta G_{\text{DNA:DNA}}$ / $\Delta G_{\text{RNA:DNA}}$) | Test | SMD $+0.060$ | KS $0.054$ | Mild shift across splits |
| Max covariate shift vs development | Donor val. ($\Delta G_{\text{RNA:DNA}}$ / $\Delta G_{\text{RNA:DNA}}$) | Validation | SMD $-0.481$ | KS $0.206$ | Expected family clustering (GC $+0.416$) |
| Max covariate shift vs development | Donor test ($\Delta G_{\text{DNA:DNA}}$ / $\Delta G_{\text{DNA:DNA}}$) | Test | SMD $+0.154$ | KS $0.107$ | Expected family clustering (GC $-0.114$) |

*SMD denotes standardised mean difference; KS denotes two-sample Kolmogorov–Smirnov statistic.*

**Supplementary Table S4 | Effective 12-mismatch weights, empirical survival residuals and optical UV-melting RNA–DNA penalties.**

| RNA–DNA mismatch | Target $n$ (1-mm) | Target adj. residual (± s.e.) | ThermoSpan pred. survival (Target / Donor) | Target eff. weight | Donor eff. weight | Sugimoto 2000 UV penalty (kcal/mol) | Watkins/Sugimoto UV $\Delta\Delta G^\circ_{37}$ (kcal/mol) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| rG·dT | 387 | $+0.288 \pm 0.030$ | $+0.286$ / $+0.363$ | $-0.094$ | $-0.258$ | 0.20 | 0.20 |
| rU·dG | 381 | $+0.048 \pm 0.018$ | $+0.056$ / $+0.126$ | $-0.041$ | $-0.147$ | 1.15 | 1.15 |
| rA·dG | 377 | $-0.037 \pm 0.012$ | $-0.037$ / $-0.023$ | $-0.194$ | $-0.532$ | 1.55 | 1.55 |
| rG·dA | 388 | $-0.006 \pm 0.016$ | $-0.015$ / $+0.037$ | $-0.343$ | $-0.580$ | 1.65 | 1.65 |
| rA·dC | 387 | $-0.038 \pm 0.013$ | $-0.039$ / $+0.031$ | $-0.381$ | $-0.360$ | 1.75 | 1.75 |
| rU·dC | 388 | $-0.070 \pm 0.012$ | $-0.056$ / $-0.137$ | $-0.577$ | $-0.856$ | 2.45 | 2.45 |
| rC·dA | 381 | $-0.051 \pm 0.014$ | $-0.049$ / $-0.107$ | $-0.464$ | $-0.795$ | 2.85 | 2.85 |
| rC·dU (rC·dT) | 377 | $-0.046 \pm 0.012$ | $-0.046$ / $-0.098$ | $-0.533$ | $-0.926$ | 3.05 | 3.05 |
| rU·dT | 385 | $+0.005 \pm 0.016$ | $+0.006$ / $-0.031$ | $-0.536$ | $-0.691$ | 2.05 | 2.93 |
| rG·dG | 381 | $-0.057 \pm 0.011$ | $-0.047$ / $-0.031$ | $-0.215$ | $-0.501$ | 1.25 | 4.16 |
| rA·dA | 385 | $+0.019 \pm 0.017$ | $+0.003$ / $+0.038$ | $-0.323$ | $-0.579$ | 2.40 | 4.21 |
| rC·dC | 381 | $-0.060 \pm 0.012$ | $-0.065$ / $-0.169$ | $-0.620$ | $-1.087$ | 3.25 | 5.88 |

*ThermoSpan predicted survival reports covariate-adjusted single-mismatch residuals ($\mu$) from full dual-strand duplex-competition predictions (rG·dT $\gg$ rU·dG because rG·dT opens a weaker dA:dT substrate base pair than dG:dC for rU·dG; empirical donor residuals $+0.353$ versus $+0.121$), whereas effective weights sum only partial mismatch-indicator terms (elevating both wobbles above all ten non-wobble lesions). Correlations across the 12 pairings for partial effective weights against Sugimoto et al. [18] penalties yield $\rho = 0.874$ ($p = 1.0 \times 10^{-4}$) for target and $\rho = 0.916$ ($p = 1.0 \times 10^{-4}$) for donor; against Watkins and Sugimoto [19] $\Delta\Delta G^\circ_{37}$ they yield $\rho = 0.608$ ($p = 0.039$) and $\rho = 0.636$ ($p = 0.031$).*

**Supplementary Table S5 | Positional mismatch sensitivity across p1–p11 aligned to IS621 cryo-EM structures and domain unfolding costs.**

| Position | Sub-guide | Target $n$ (1-mm) | Target mean drop ($\Delta y$ / $\Delta\eta$) | Target $p_{\text{unp}}$ weight | Donor $n$ (1-mm) | Donor mean drop ($\Delta y$ / $\Delta\eta$) | Donor $p_{\text{unp}}$ weight | Verified IS621 structural contact (PDB: 8WT6–8WT8) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| p1 | LTG / LDG | 450 | $-0.699$ / $-0.653$ | $-0.027$ | 660 | $-0.632$ / $-0.814$ | $-0.082$ | Outer duplex end; Tnp hydrophobic wedge (Y264, M265, M268) |
| p2 | LTG / LDG | 444 | $-0.861$ / $-0.596$ | $-0.013$ | 660 | $-0.721$ / $-0.816$ | $-0.066$ | Proximal left stem duplex stacking |
| p3 | LTG / LDG | 582 | $-0.676$ / $-0.553$ | $-0.023$ | 660 | $-0.667$ / $-0.718$ | $-0.083$ | Left duplex stem propagation |
| p4 | LTG / LDG | 430 | $-0.743$ / $-0.658$ | $-0.021$ | 660 | $-0.746$ / $-0.918$ | $-0.076$ | Native TBL G53·dT wobble pairing site |
| p5 | LTG / LDG | 552 | $-0.673$ / $-0.667$ | $-0.008$ | 660 | $-0.834$ / $-1.105$ | $-0.055$ | Pre-hand-shake stem transition |
| p6 | LTG / LDG + HSG | 450 | $-0.798$ / $-0.856$ | $-0.008$ | 660 | $-0.764$ / $-0.916$ | $-0.078$ | Simultaneous bottom-strand LTG/LDG and top-strand post-TSE hand-shake switch (TBL U82 / DBL U167) |
| p7 | LTG / LDG + HSG | 498 | $-0.701$ / $-0.776$ | $-0.010$ | 660 | $-0.758$ / $-1.144$ | $-0.072$ | Simultaneous bottom-strand LTG/LDG and top-strand post-TSE hand-shake switch (TBL A81 / DBL G166; pre-TSE G166·dC7 lock) |
| p8–p9 | CT core | — | — | — | — | — | — | Invariant CT core recognised by RuvC (G63, A61, N84); cleavage between p9 and p10 |
| p10 | RTG / RDG | 644 | $-0.911$ / $-0.741$ | $+0.013$ | 660 | $-0.798$ / $-0.954$ | $-0.004$ | Top-strand cleavage exit flanking composite RuvC–Tnp site (S241, D11/E60/D102/D105) |
| p11 | RTG / RDG | 548 | $-0.855$ / $-0.475$ | $+0.010$ | 660 | $-0.757$ / $-0.883$ | $+0.022$ | Right-arm propagation where unpairedness weights diverge; distal to DBL-specific U159–U160 bulge between p12 (G161) and p13 (U158) |

*Matched-guide deciles of $\Delta G_{\text{open}}$ reach peak yields in decile 6 for targets ($5.29$ kcal/mol mean cost, $1.268$ yield, $88.3\%$ active) and decile 5 for donors ($6.36$ kcal/mol, $1.272$ yield, $73.1\%$ active), dropping to $0.831$ ($70.6\%$ active) at $9.34$ kcal/mol (target decile 10) and $0.402$ ($31.1\%$ active) at $11.67$ kcal/mol (donor decile 10).*

**Supplementary Table S6 | Cross-loop physical transfer across cohorts and matched-donor gradient-boosted tree residual anatomy.**

| Analysis category | Feature / transfer direction | Metric / cohort | Value | Notes |
| :--- | :--- | :--- | :---: | :--- |
| Cross-loop 57-invariant | Target $\rightarrow$ Donor | Development / Validation / Test zero-shot $\rho$ | $0.464$ / $0.455$ / $0.416$ | Mean family-disjoint transfer |
| Cross-loop 57-invariant | Target $\rightarrow$ Donor | Development / Validation / Test recalibrated $R^2$ | $0.244$ / $0.202$ / $0.161$ | 1D development spline only |
| Cross-loop 57-invariant | Donor $\rightarrow$ Target | Development / Validation / Test zero-shot $\rho$ | $0.555$ / $0.574$ / $0.581$ | Higher transfer to canonical TBL |
| Cross-loop 57-invariant | Donor $\rightarrow$ Target | Development / Validation / Test recalibrated $R^2$ | $0.386$ / $0.367$ / $0.410$ | 1D development spline only |
| Donor matched GBDT top feature 1 | DBL position 7 = C (HSG base) | Permutation importance | $0.358 \pm 0.005$ | Top driver of $+0.033$ unrounded gap |
| Donor matched GBDT top feature 2 | Core unpaired probability | Permutation importance | $0.093 \pm 0.003$ | Local structural accessibility |
| Donor matched GBDT top feature 3 | LDG position 1 DNA = T (p1) | Permutation importance | $0.060 \pm 0.002$ | Flanking sequence composition |
| Donor homopolymer residual | LDG four-adenosine tract (rA4) | Mean residual ($n = 52$) | $-0.268$ | Discrete non-duplex deficit |
| Donor homopolymer residual | LDG four-uridine tract (rU4) | Mean residual ($n = 13$) | $-0.173$ | Distinct from intrinsic rU4 termination |
| Donor homopolymer residual | LDG four-cytosine tract (rC4) | Mean residual ($n = 73$) | $+0.180$ | Mild enrichment |

**Supplementary Table S7 | Per-construct *E. coli* NZ_CP053602.1 off-target AUPRC (post-masking correction) and human enIS621 locus summary.**

| Construct / human locus | Arm class / assay | TBL pool / pos. (distal) | TBL BridgeEvaluator | TBL 14-mer Levenshtein | TBL ThermoSpan 11-bp | TBL ThermoSpan 14-bp | DBL ThermoSpan 11-bp | DBL 14-bp target-scale |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Construct 1 (WT donor) | 4-bp RTG | 17,808 / 11 (2) | 0.040 | 0.159 | 0.160 | **0.250** | 0.0002 | 0.0002 |
| Construct 2 (WT donor) | 4-bp RTG | 20,856 / 12 (32) | 0.022 | 0.036 | **0.218** | 0.099 | 0.180 | 0.210 |
| Construct 3 (WT donor) | 4-bp RTG | 15,213 / 6 (18) | 0.215 | 0.040 | **0.327** | 0.183 | 0.183 | 0.264 |
| Construct 4 (WT donor) | 4-bp RTG | 20,992 / 7 (9) | 0.055 | 0.186 | 0.248 | **0.437** | 0.009 | 0.314 |
| Construct 1 (WT donor) | 7-bp RTG | 17,808 / 10 (3) | 0.065 | 0.296 | 0.118 | **0.483** | 0.200 | 0.051 |
| Construct 2 (WT donor) | 7-bp RTG | 20,856 / 8 (18) | 0.049 | 0.185 | **0.304** | 0.302 | 0.115 | 0.206 |
| Construct 3 (WT donor) | 7-bp RTG | 15,213 / 5 (5) | 0.462 | 0.263 | **0.558** | 0.330 | 0.022 | 0.532 |
| Construct 4 (WT donor) | 7-bp RTG | 20,992 / 6 (8) | 0.031 | 0.158 | 0.285 | **0.373** | 0.014 | 0.342 |
| Pooled pre-masking fix (8 constructs) | 14-bp leaked mask | 149,742 / 65 (95) | 0.054 | 0.134 | 0.129 | 0.193 | — | — |
| Pooled post-masking fix (8 constructs) | True-arm mask | 149,738 / 65 (95) | 0.055 | 0.144 | 0.143 | **0.203** | 0.049 | **0.146** |
| Human enIS621 chromosomal ($n = 8$) | Guo et al. Fig. 2d/2f | $n = 8$ each | — | — | $\rho = -0.69$ to $+0.14$ | — | — | — |
| Human enIS621 OXA1L GUIDE-seq | Target / Donor / Pooled | 11 / 17 / 28 vs 20 bg | — | — | AUROC $0.657$ | — | AUROC $0.571$ | Pooled $0.607$ |

*Pre-masking macro-averaged TBL AUPRC across all eight constructs rose from 0.245 to 0.277 (11-bp) and from 0.297 to 0.307 (14-bp) after correcting intended on-target masking.*
