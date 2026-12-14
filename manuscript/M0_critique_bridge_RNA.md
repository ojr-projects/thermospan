# M0 Critique — Bridge RNA (IS621) Biophysical Efficiency & Off-Target Model

*Senior-referee stress test of the Hero_v02 manuscript project. 13 December 2026.*

---

## 1. Does this matter in late 2026?

Partly — but not where it's currently aimed.

The field's centre of gravity moved decisively during 2026, and it moved away from IS621-in-E.-coli. ISCro4 from *Citrobacter rodentium* turned out to have robust activity in human cells, with a cryo-EM structure of the ISCro4 synaptic complex explaining the enhanced activity (Science 2026). Co-optimisation of the bRNA scaffold with ISCro4 has since produced up to 29.8-fold activity gains, single-AAV delivery, and a 315-kb inversion in rice (Trends Biotechnol., Aug 2026). A late-2026 referee at Nat. Commun. reads "IS621, E. coli plasmid screens, 11-bp loops, fails on human loci" and mentally files it as a 2024-vintage system. That is a framing problem, not a quality problem, but it is *the* framing problem.

Two things rescue it, and the paper should be built on them rather than on efficiency prediction:

**(a) Bacterial bridge recombination is now a real application area with a real guide-design failure mode.** IS621 has been shown to function broadly across bacterial phyla, with cargo insertions mapping to the programmed 16S target, to off-target sites with sequence similarity to it, and rarely to donor-like sequences; in *B. thetaiotaomicron* insertions split between the intended site and a single-mismatch off-target in a pectinesterase gene (bioRxiv, Apr 2026). That is literally the mm=1 regime deciding whether a microbiome-engineering experiment works. The strongest result here — mm=1 ranking, +0.10–0.26 R² over GBDT and M0, replicated across two held-out vaults — directly addresses it. Nobody else has a quantitative model for it.

**(b) The physics modelled is substrate-level, not enzyme-level.** Dual-strand heteroduplex competition, loop occlusion and RNA:DNA mismatch geometry should hold for ISCro4 and ISPpu10 too. But that has not been tested, so right now it is a sales claim rather than a finding. This is the single most important thing standing between the paper that exists and the paper worth having.

So: the project makes sense. The *flagship* framing does not, yet.

---

## 2. Where there is egg on our face

Ranked by how fast a hostile referee finds it.

### 2.1 The 14-mer Levenshtein tie is the paper-killer as written
On the programmed-construct TBL channel, a parameter-free string distance matches the model (0.1335 vs 0.1291), and on the DBL half-match channel it beats it nearly 3-fold (0.1419 vs 0.0491). The reason is known — MOESM3 held positions 12–14 invariant — but "our training data couldn't see it" is a limitation, not a defence. Any abstract claiming superior off-target ranking dies here.

Note too that WT IS621 is the *easy* case: the WT specificity profile is dominated by a single motif at REP elements, with 74.5% of insertion sites matching the natural target sequence (Durrant et al. 2024), so AUPRC 0.85 on WT is substantially a motif-recovery result. The programmed channels are the honest test, and there the model currently ties or loses. **P2 is not optional.**

### 2.2 The spline link is an unexamined confound
26–62% zeros absorbed by a floor-saturating cubic link, then +0.19–0.24 R² over M0. First referee question: is M0 fitted with the *same* link? If not, an unknown fraction of the headline gain is censoring handling, not biophysics. If yes, say so explicitly in the figure legend. Cheap to pre-empt, expensive to be caught on.

### 2.3 The ceiling comparison is selectively flattering
Hitting 93–95% of single-replicate r₁₂² is reported while the two-replicate Spearman–Brown ceiling sits at 0.935 and the model is at 0.67. r₁₂² is roughly a *lower bound* on the achievable ceiling, not the ceiling. Use SB consistently in the abstract; report r₁₂² only as the per-replicate noise floor. Otherwise referees assume the flattering comparator was chosen deliberately, and that colours how they read everything else.

### 2.4 "Govern" cannot survive with GBDT ahead on Donor mm=0
0.768 vs 0.734 (VAULT_FINAL), 0.714 vs 0.689 (DEV). If an off-the-shelf tree beats the mechanistic model in the main regime, the mechanism has not been shown to *govern* efficiency; what has been shown is that it explains a large, interpretable share and wins decisively where mismatches matter. Say that instead — it is still a good claim.

### 2.5 Target mm=2 at −0.071 OOD, worse than a mononucleotide baseline at +0.043
Put this in the abstract-adjacent text ourselves. If a referee finds it after reading an off-target-ranking claim, credibility on everything else drops.

### 2.6 The human section is not a finding at n=8/11/17
AUROC 0.657 and 0.571, ρ = −0.03, eight loci. One cannot publish "the chromatin barrier" from that; one can publish "our bacterial model does not transfer zero-shot to human endogenous loci (n=8; underpowered)". Claiming a *boundary* invites a referee to demand the mammalian experiment we can't do — that is how papers die in review.

Note also that in human cells the configuration matters a lot: off-target integration site counts differed substantially between bRNA formats (23 and 48 for ebRNA/tebRNA vs 42 and 139 for tbRNA configurations), suggesting DBL-dependent target selection improves specificity (Guo et al., Nat. Commun. 2026). So the tebRNA negative result is entangled with scaffold format, not cleanly attributable to chromatin.

### 2.7 "Cross-loop physical invariance" overclaims
ρ ≈ 0.42–0.58, recalibrated R² 0.16–0.41 is *partial* transfer. Called partial transfer it is a nice supporting result; called invariance it forces defence of a word we don't need.

### 2.8 Reconstructed Donor counts need a provenance check
Donor × DBL was rebuilt from raw PRJNA1013328 FASTQs. Before submission, run the same pipeline on the Target × TBL raws and show recovery of MOESM3's published counts to a stated concordance. Without that, half the data is unverifiable by a reviewer, and a sceptical one will say so.

---

## 3. Framing stress-test (N1–N3)

**N1 as written — fails.** "Govern" + mammalian silence + off-target baseline tie. A late-2026 referee will also ask "why not ISCro4?", and there is currently no answer.

**N1 narrowed — survives, and is the right paper.** Spine: *mismatch tolerance and dual-strand heteroduplex competition quantitatively determine bridge-RNA recombination efficiency and off-target site selection in bacteria.* The mismatch regime leads. Loop-unfolding occlusion and the 16-state strand-exact geometry are the mechanistic core. Off-target claims narrowed to WT genome-wide plus mismatch-level ranking, with the 14-mer comparison stated openly and addressed by P2. Human data demoted to a scope paragraph.
- Target: **Nucleic Acids Research**.
- **Genome Biology** if the resource angle (reconstructed Donor dataset + scorer) can carry weight.
- **Nat. Commun.** only with P1 structural corroboration *and* P2 cross-ortholog transfer landing positive.

**N2 — survives trivially, but caps the ceiling and ages badly.** A strictly-prokaryotic IS621 scorer published in 2027 gets superseded by the first mammalian ISCro4 scorer, and someone is certainly building that now. The template already exists in adjacent systems: OptiPrime, a mechanistic ML model of prime-editing efficiency, reached Nature Biotechnology on exactly this "mechanism-based, interpretable" pitch. Keep N2 as the fallback if P2 fails, not as the plan.

**N3 — no.** "Why BridgeEvaluator fails" is a 400-word letter, not a paper, and a negative human result alone is unpublishable. Shelving would waste the mismatch-geometry result, which is the genuinely new thing here and has no competitor.

**Strategic note.** The fact that this sits in a queue with four other solo manuscripts argues *for* spending four to eight weeks on P1+P2 rather than against it. This is the one with an external, independently-cited mechanism (cryo-EM, UV-melting tables, a live application field) to anchor it. More upside per week invested than a fast preprint of the current draft — and the current draft has a specific, findable flaw that would attach to our name.

---

## 4. P1–P4 ranked, with stop bars

### P2 — do first
Highest payoff; directly neutralises the worst referee finding, and the cross-ortholog half converts this from "an IS621 paper" to "a bridge-recombinase paper."

- **Go/no-go (a), p12–14 extension:** the analytical Sugimoto/SantaLucia extension must beat Full14mer NegLev on the programmed TBL channel with a paired bootstrap CI on ΔAUPRC excluding zero, *and* come within noise of Full14mer on the DBL channel. If it beats on TBL but still loses 3-fold on DBL, report the DBL loss prominently and scope the off-target claim to the TBL channel only.
- **Go/no-go (b), cross-ortholog:** zero-shot Spearman ρ ≥ 0.30 on ISCro4 or Patel multi-phyla data, recalibration-free. Below that, report as a negative and scope the title to IS621.
- Pre-register both bars in writing before looking.
- **Time-box: 3 weeks.** Do not let the ortholog work become a second paper.

### P1 — do second, and pre-commit to the failure branch
Cheap, and the Sugimoto/Watkins figure is the one that makes a referee believe the mechanism rather than the fit.

- **Go/no-go:** 12 mismatch coefficients vs UV-melting ddG, Spearman ≥ 0.6 with a permutation p-value. If it fails, delete every "recovers mismatch chemistry" phrase from the manuscript — including the rG·dT ≫ rU·dG line, which currently does a lot of rhetorical work. Decide that now, not after seeing the number.
- PDB contact mapping: nice-to-have, one panel, one paragraph. Do not build a structural analysis pipeline.
- **The GBDT-on-Donor diagnosis belongs here and is more interesting than currently framed.** The ≥4-nt poly(A) residual (r = −0.084) is Donor-specific, and poly(A) in the DNA target is poly(U) in the bRNA loop — i.e. an intrinsic-terminator-like / RNAP-slippage effect on bRNA *transcription* in E. coli, not on recombination. If SHAP interactions on the GBDT point the same way, this is a mechanistically distinct fifth block (guide expression, not guide chemistry) and a clean explanation for why a tree wins in exactly one regime. That's a result, not a patch.

### P4 — do it, timeboxed to a few days, treat as cost-of-entry
Not scientific payoff, but a scorer without `pip install` and a frozen model artefact is uncitable and, at Bioinformatics, desk-rejectable. Freeze weights, version the model, no feature creep.

### P3 — cut as specified; keep one reframed piece
Two-factor chromatin × biophysics on n=8 loci cannot reach significance; running it and reporting a null makes the mammalian weakness central to the paper instead of peripheral.

There *is* a powered version: Guo et al.'s genome-wide UDiTaS off-target site sets, not their eight on-target loci. Hundreds-to-thousands of sites, and the question (does biophysics add to sequence match for off-target site *ranking* in human cells?) is answerable. That is a one-figure addition with real value; the n=8 on-target analysis is not.

If human data is touched at all, the full 280-nt RNAfold test is worth doing purely as a scope check — if the 177-nt core folding features are destroyed by the extended scaffold, that explains the transfer failure without invoking chromatin, and it's a cleaner limitation to own.

**Rough order:** P2 → P1 → P4 → (P3-reframed, optional single figure).

---

## 5. The biggest blind spot

### Primary: we are modelling a reversible reaction as if it were a forward binding problem

IS621 recombination is bidirectional — insertion, excision and inversion are the same chemistry run in different directions — and the half-match work makes this concrete: excluding canonical LT–RT events, donor half-match sites capture ~47% of non-target insertion reads across programmed bridge RNAs, suggesting off-target propensity is an intrinsic feature of the ability to recombine at half-matches.

Measured CPM is a net steady-state of forward recombination, reverse recombination, and re-recombination of the product, over hours in cells. The heteroduplex ΔΔG features are being interpreted as *synapsis* stability — but a loop:DNA duplex that is more stable in the forward direction is also more stable in the product, which can favour the reverse reaction. The sign and magnitude of the dominant block may therefore report a mixture of two opposing processes, with the mixture weight differing between Target and Donor loops and between assay formats.

This matters three ways:
1. It is the most likely true reason Target→Donor transfer is weaker than Donor→Target (ρ 0.42 vs 0.58 — an asymmetry pure substrate physics should not predict).
2. It is what a referee from the structural side will ask, in the form "what exactly does your ΔG feature mean mechanistically?"
3. **It is testable with data already in hand.** Durrant's insertion, excision and inversion assay formats have different forward/reverse balance, so the fitted coefficient on the same heteroduplex features should shift systematically between them. If it does, that is a mechanistic result nobody has published, and it explains our own transfer asymmetry. If it doesn't, it is a robustness check that pre-empts the objection. Either outcome is worth more than P3.

### Runner-up: guide-centric model vs locus-centric question
The model scores *guides*, while a practitioner's question is locus-centric — "I want cargo at gene X; which target/donor pair should I use, and will it work?" The screens vary the bRNA against a largely fixed target architecture, so the deployable inference (choosing among candidate sites in a given genome, including CT core placement and local context) is adjacent to, not identical with, what has been validated. One figure framing the model as site-selection triage over a real genome — the *B. theta* or 16S cases from the multi-phyla work — would close most of that gap and make the paper usable by the people who would actually cite it.

---

## 6. The one thing that would change venue tier

There is zero wet lab, and the 5.85×/5.30× selection-yield claims are retrospective.

The groups doing bacterial bridge editing have exactly the assay that would make them prospective, and one of them has already been bitten by a single-mismatch off-target in *B. theta* — which is the model's best regime. A prospective top-20-vs-random test in someone else's hands turns an NAR paper into a Nat. Commun. candidate, and costs an email rather than a month.

---

## Sources

- Durrant et al., *Nature* 2024 — Bridge RNAs direct programmable recombination of target and donor DNA. https://www.nature.com/articles/s41586-024-07552-4
- Programmable genome editing in human cells using RNA-guided bridge recombinases (ISCro4), *Science* 2026. https://www.science.org/doi/10.1126/science.adz1884
- Engineering RNA-guided bridge recombinases for precise large-scale genome editing, *Trends in Biotechnology*, Aug 2026. https://www.cell.com/trends/biotechnology/abstract/S0167-7799(26)00321-5
- Bridge recombinase enables versatile rewriting of bacterial genomes, bioRxiv, Apr 2026. https://www.biorxiv.org/content/10.64898/2026.04.29.721476v1.full
- Half-match recombination drives bridge RNA-guided excision and off-target insertion, bioRxiv, Aug 2026. https://www.biorxiv.org/content/10.64898/2026.08.31.748434v2.full
- Guo et al., Optimization of IS621 recombinase/bridge RNA-directed recombination for precise insertion of large DNA fragments in human cells, *Nat. Commun.* 2026. https://www.nature.com/articles/s41467-026-74164-z
- Mechanistic machine learning for prediction of prime editing outcomes (OptiPrime), *Nat. Biotechnol.* 2026. https://www.nature.com/articles/s41587-026-03261-7
- ISPpu10 is a structure-gated bridge RNA recombinase, bioRxiv 2026. https://www.biorxiv.org/content/10.64898/2026.03.19.712850v1.full
