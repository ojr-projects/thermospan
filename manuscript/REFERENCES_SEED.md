# Seed References (`REFERENCES_SEED.md`) — `11_bridge_rna_biophysics`

> **Format:** Canonical `[1]` bracketed house style (`GOVERNANCE.md` §6.4 Rule 4):
> `[N] Last, F. M. et al. (Year). Article title in sentence case. *Journal Name* **vol**(issue), pages. https://doi.org/...`
> **Ordering:** Ordered strictly by first appearance in `OUTLINE.md` (`1. Introduction` → `2. Results` → `3. Discussion` → `4. Methods`).
> **Provenance tags:** Every entry carries its verified local cache/inspection depth tag (`FULL_TEXT`, `ABSTRACT_ONLY`, `CODE_INSPECTED`, or `STANDARD_BACKGROUND`) for Stage `M6` dual independent reference verification.

---

## Canonical Numbered Reference List

[1] Durrant, M. G. et al. (2024). Bridge RNAs direct programmable recombination of target and donor DNA. *Nature* **630**(8018), 984–993. https://doi.org/10.1038/s41586-024-07552-4
- *Depth:* `FULL_TEXT` (`PMC11208160` cached at `scratch/cld319_bridge_rna_epistasis/literature/text/durrant2024_bridge_rna.md`; `BridgeRNADesigner` source `CODE_INSPECTED` at `scratch/cld319_bridge_rna_epistasis/literature/text/bridgernadesigner_classes.py.md`).
- *Role:* Primary IS621 discovery, in-cell *E. coli* plasmid oligo screens (`MOESM3`, `PRJNA1013328`), *E. coli* genomic insertion profiling, and `BridgeRNADesigner` baseline.

[2] Hiraizumi, M. et al. (2024). Structural mechanism of bridge RNA-guided recombination. *Nature* **630**(8018), 994–1002. https://doi.org/10.1038/s41586-024-07570-2
- *Depth:* `FULL_TEXT` (`PMC11208158` cached at `scratch/cld319_bridge_rna_epistasis/literature/text/hiraizumi2024_cryoem_is621.md`).
- *Role:* Cryo-EM structures of the IS621 synaptic tetramer (`PDB: 8WT6, 8WT7, 8WT8`), dual-strand `LTG`/`RTG` and `LDG`/`RDG` pairing (no displaced ssDNA R-loop), distal outer duplex-end `Tnp` hydrophobic wedges (`Y264/M265/M268` at `p1` and `p14`), flipped-out scaffold bases (`A43/A67` in `TBL`, `A116/A150` in `DBL`), native `bRNA` `rG·dT` guide nucleotides (`TBL G53` at `p4` in `LTG`, `DBL G161` at `p12` in `RDG`), `RuvC` `p8–p9` core readout (`G63/A61/N84`), composite `RuvC–Tnp` `S241` + `D11/E60/D102/D105` top-strand cleavage between `p9` and `p10`, `U159–U160` `RDG` bulge between `p12` (`G161`) and `p13` (`U158`), distal to `p11`, `p6–p7` handshake guide (`TBL A81–U82` / `DBL G166–U167`), and *trans*-dimeric two-bRNA assembly (`C95`–`A110` ~80 Å separation).

[3] Guo, J. et al. (2026). Optimization of IS621 recombinase/bridge RNA-directed recombination for precise insertion of large DNA fragments in human cells. *Nature Communications* **17**, 7234. https://doi.org/10.1038/s41467-026-74164-z
- *Depth:* `FULL_TEXT` (`PMC13396178` cached at `scratch/cld319_bridge_rna_epistasis/literature/text/optimization_is621_2026_natcomm.md`, plus `MOESM4`, `MOESM5`, `MOESM6`, `MOESM11` inspected locally).
- *Role:* Human `enIS621-tebRNA` (`A119R/H138R/V293Q`, post-Csy4 split 280-nt precursors into 111-nt + 169-nt domains, `Delete-2bp` 2.64-fold boost, `n = 8` endogenous chromosomal boundary, `OXA1L` GUIDE-seq null vs no-bRNA control, and non-UMI UDiTaS ddPCR caveat).

[4] Perry, N. T. et al. (2026). Megabase-scale human genome rearrangement with programmable bridge recombinases. *Science* **391**(6790), eadz0276. https://doi.org/10.1126/science.adz0276
- *Depth:* `ABSTRACT_ONLY` (`PMID:40997214` cached at `scratch/11_bridge_rna_biophysics/literature/text/perry2026_iscro4_science_abstract.md`).
- *Role:* `ISCro4` human genome engineering context (up to 20% insertion, 82% specificity, 0.93 Mb rearrangements) defining cross-ortholog scope beyond `IS621`.

[5] Pelea, O. et al. (2026). Programmable genome editing in human cells using RNA-guided bridge recombinases. *Science* **391**(6790), eadz1884. https://doi.org/10.1126/science.adz1884
- *Depth:* `ABSTRACT_ONLY` + `CODE_INSPECTED` (`PMID:41642947` cached at `scratch/11_bridge_rna_biophysics/literature/text/pelea2026_iscro4_cutrun_abstract.md`; `yehcd/bits` & `Schwank-Lab/ISCro4_Pelea_2026` `Code_S1`/`Code_S6` inspected at `scratch/11_bridge_rna_biophysics/literature/text/pelea2026_bits_and_code_s1_s6.md`).
- *Role:* `ISCro4` structural and CUT&RUN human-cell specificity profiling (`BITS` experimental peak caller + unweighted 14-nt mismatch enumerator; confirms no *in silico* thermodynamic scorer exists).

[6] Gao, R. et al. (2026). Engineering RNA-guided bridge recombinases for precise large-scale genome editing. *Trends in Biotechnology*. https://doi.org/10.1016/j.tibtech.2026.07.025
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/11_bridge_rna_biophysics/literature/text/gao2026_tibtech_bridge_abstract.txt`).
- *Role:* AI-assisted directed evolution and scaffold co-optimisation of `ISCro4` in plants (315-kb rice inversion) and mammalian cells (single-AAV delivery).

[7] Patel, J. et al. (2026). Bridge recombinase enables versatile rewriting of bacterial genomes. *bioRxiv*. https://doi.org/10.64898/2026.04.29.721476
- *Depth:* `ABSTRACT_ONLY` + `CODE_INSPECTED` (`scratch/11_bridge_rna_biophysics/literature/text/patel2026_bacteria_biorxiv_abstract.txt`; `jayman1466/BridgeEvaluator` v1.0.0 full source at `scratch/11_bridge_rna_biophysics/literature/text/bridgeevaluator_code.txt` & `bridgeevaluator_README.md`; bioRxiv full text Cloudflare-gated — flagged for `M6` triage if needed).
- *Role:* Multi-phyla bacterial genome rewriting (`142 kb` insertion, `2.3 Mb` inversion, `TRADE`, `examples/btheta_BT1927.csv` with `9` exact and `155` `1-mm` genomic candidates) and mandatory 2026 `BridgeEvaluator` v1.0.0 (`RNA.fold` MFE + `RNAforester` + leading-11-mer Levenshtein) comparator.

[8] Cui, L. & Bikard, D. (2016). Consequences of Cas9 cleavage in the chromosome of Escherichia coli. *Nucleic Acids Research* **44**(9), 4243–4251. https://doi.org/10.1093/nar/gkw223
- *Depth:* `FULL_TEXT` (`PMC4872102`, verified open-access).
- *Role:* Experimental demonstration that Cas9 chromosomal double-strand cleavage is lethal in *E. coli* lacking efficient NHEJ/repair.

[9] Vento, J. M., Crook, N. & Beisel, C. L. (2019). Barriers to genome editing with CRISPR in bacteria. *Journal of Industrial Microbiology and Biotechnology* **46**(9–10), 1327–1341. https://doi.org/10.1007/s10295-019-02195-1
- *Depth:* `FULL_TEXT` (`PMC7301779`, verified open-access).
- *Role:* Review establishing Cas9 chromosomal DSB lethality across non-model bacteria and gut commensals.

[10] Xie, B. et al. (2026). Half-match recombination drives bridge RNA-guided excision and off-target insertion. *bioRxiv*. https://doi.org/10.64898/2026.08.31.748434
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/cld319_bridge_rna_epistasis/literature/text/xie2026_half_match_biorxiv.md`).
- *Role:* Demonstrates that `DBL`-only half-match recognition accounts for ~47% of non-target *E. coli* insertion reads, directly motivating our decomposed two-channel (`TBL` and `DBL`) bacterial off-target reporting.

[11] Hu, K., Xie, B., Yang, H. & Rubin, B. E. (2026). Canonically minimal RNA-guided insertion sequences expand into large elements that disseminate antimicrobial resistance. *bioRxiv*. https://doi.org/10.64898/2026.08.14.744561
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/11_bridge_rna_biophysics/literature/text/hu2026_amr_is110_biorxiv_abstract.md`).
- *Role:* Natural bacterial `IS110` expansion up to ~100 kb mobilising antimicrobial-resistance and heavy-metal cargo via mismatch-tolerant and half-match sequence recognition.

[12] Sun, G. et al. (2026). Systematic mapping of the prokaryotic noncoding sequence space with a genomic language model. *bioRxiv*. https://doi.org/10.64898/2026.10.21.760802
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/11_bridge_rna_biophysics/literature/text/sun2026_prokaryotic_glm_biorxiv_abstract.txt`).
- *Role:* Metagenomic discovery of natural bridge RNA variants with longer guide recognition loops (orthogonal to within-scaffold quantitative efficiency biophysics).

[13] Ali Agha, A. S. A. et al. (2026). Programmable RNA-guided DNA recombination: mechanisms, engineering, and applications. *Biomedicines* **14**(9), 2008. https://doi.org/10.3390/biomedicines14092008
- *Depth:* `FULL_TEXT` (`PMC13604230` cached at `scratch/cld319_bridge_rna_epistasis/literature/text/review_brna_2026_biomedicines.md`).
- *Role:* Late-2026 comprehensive review identifying quantitative bridge RNA activity prediction and genome-wide mismatch/off-target specificity as key unresolved gaps.

[14] Höchsmann, M., Töller, T., Giegerich, R. & Kurtz, S. (2003). Local similarity in RNA secondary structures. *Proceedings of the IEEE Computer Society Bioinformatics Conference (CSB 2003)*, 159–168. https://doi.org/10.1109/CSB.2003.1227339
- *Depth:* `STANDARD_BACKGROUND` (algorithmic reference for `RNAforester` executed live via `BridgeEvaluator` v1.0.0).
- *Role:* Underlying tree-alignment structural similarity algorithm (`RNAforester`) used by `BridgeEvaluator`.

[15] Otwinowski, J., McCandlish, D. M. & Plotkin, J. B. (2018). Inferring the shape of global epistasis. *Proceedings of the National Academy of Sciences of the United States of America* **115**(32), E7550–E7558. https://doi.org/10.1073/pnas.1804015115
- *Depth:* `STANDARD_BACKGROUND` (verified bibliographic metadata and DOI online).
- *Role:* Foundational deep mutational scanning global epistasis regression framework separating an additive latent trait from a smooth nonlinear measurement map.

[16] Tareen, A., Kooshkbaghi, M., Posfai, A., Ireland, W. T., McCandlish, D. M. & Kinney, J. B. (2022). MAVE-NN: learning genotype-phenotype maps from multiplex assays of variant effect. *Genome Biology* **23**, 98. https://doi.org/10.1186/s13059-022-02661-7
- *Depth:* `STANDARD_BACKGROUND` (verified bibliographic metadata and DOI online).
- *Role:* Quantitative latent-phenotype global epistasis modelling (`MAVE-NN`) showing assay floor/saturation nonlinearities induce spurious combinatorial epistasis.

[17] Ichimura, H. (1993). Semiparametric least squares (SLS) and weighted SLS estimation of single-index models. *Journal of Econometrics* **58**(1–2), 71–120. https://doi.org/10.1016/0304-4076(93)90114-K
- *Depth:* `STANDARD_BACKGROUND` (verified bibliographic metadata and DOI online).
- *Role:* Semiparametric single-index model identification and joint linear-index / smooth-link estimation foundation from econometrics.

[18] MacKinnon, J. G., Nielsen, M. Ø. & Webb, M. D. (2023). Cluster-robust inference: A guide to empirical practice. *Journal of Econometrics* **232**(2), 272–299. https://doi.org/10.1016/j.jeconom.2022.04.001
- *Depth:* `STANDARD_BACKGROUND` (verified bibliographic metadata and DOI online).
- *Role:* Finite-sample cluster-robust CR3 (CV3) jackknife variance estimation across correlated sequence families.

[19] Farasat, I. & Salis, H. M. (2016). A biophysical model of CRISPR/Cas9 activity for rational design of genome editing and gene regulation. *PLoS Computational Biology* **12**(1), e1004724. https://doi.org/10.1371/journal.pcbi.1004724
- *Depth:* `FULL_TEXT` (`PMC4732943` cached at `scratch/11_bridge_rna_biophysics/literature/text/farasat2016_biophysical_crispr.txt`).
- *Role:* Statistical-thermodynamic strand-exchange and plasmid/chromosomal supercoiling energetic modelling (`[KNOWN / BUILT ON]` foundation and plasmid-to-chromosome discussion).

[20] Alkan, F., Wenzel, A., Anthon, C., Havgaard, J. H. & Gorodkin, J. (2018). CRISPR-Cas9 off-targeting assessment with nucleic acid duplex energy parameters. *Genome Biology* **19**, 177. https://doi.org/10.1186/s13059-018-1534-x
- *Depth:* `FULL_TEXT` (`PMC6203265` cached at `scratch/11_bridge_rna_biophysics/literature/text/alkan2018_crisproff.txt`).
- *Role:* Foundational `CRISPRoff`/`CRISPRspec` three-term nucleic-acid strand-exchange free-energy model (guide unfolding, `Sugimoto`/`Watkins` RNA:DNA hybridisation, `SantaLucia` dsDNA opening); prior-art credit and unfitted/3-scalar physical baseline.

[21] Zhang, D. et al. (2019). Unified energetics analysis unravels SpCas9 cleavage activity for optimal gRNA design. *Proceedings of the National Academy of Sciences of the United States of America* **116**(18), 8693–8698. https://doi.org/10.1073/pnas.1820523116
- *Depth:* `ABSTRACT_ONLY` (`PMID:30988204` cached at `scratch/11_bridge_rna_biophysics/literature/text/zhang2019_ucrispr_abstract.txt`).
- *Role:* `uCRISPR` unified physical free-energy framework jointly modelling on-target guide folding and off-target RNA:DNA mismatch energetics (`[KNOWN / BUILT ON]` foundation).

[22] Xiang, X. et al. (2021). Enhancing CRISPR-Cas9 gRNA efficiency prediction by data integration and deep learning. *Nature Communications* **12**, 3238. https://doi.org/10.1038/s41467-021-23576-0
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/11_bridge_rna_biophysics/literature/text/xiang2021_crispron_abstract.txt`).
- *Role:* Thermo-guided deep-learning CRISPR-Cas9 gRNA efficiency model (`CRISPRon`) contextualising hybrid thermodynamic and data-driven guide scoring.

[23] Sugimoto, N. et al. (1995). Thermodynamic parameters to predict stability of RNA/DNA hybrid duplexes. *Biochemistry* **34**(35), 11211–11216. https://doi.org/10.1021/bi00035a029
- *Depth:* `STANDARD_BACKGROUND` (canonical `R_DNA_NN1` nearest-neighbor table verified character-for-character in `scripts/extract_biophysics_dev.py` against Biopython).
- *Role:* Exact Watson–Crick `5'-RNA-3' / 3'-DNA-5'` heteroduplex nearest-neighbor enthalpy and entropy parameters.

[24] Sugimoto, N., Nakano, M. & Nakano, S. (2000). Thermodynamics–structure relationship of single mismatches in RNA/DNA duplexes. *Biochemistry* **39**(37), 11270–11281. https://doi.org/10.1021/bi000819p
- *Depth:* `ABSTRACT_ONLY` (`PMID:10985772` cached at `scratch/11_bridge_rna_biophysics/literature/text/sugimoto2000_rnadna_mismatch_abstract.txt`).
- *Role:* Abstract-verified mismatch stability hierarchy across 66 single-mismatched RNA/DNA duplexes establishing strand-asymmetric wobble stability (`rG·dT` >> `rU·dG`); parameterised as the Sugimoto 2000 abstract stability-rank scale (`0.20–3.25 kcal/mol`, placing unenumerated `rC·dC` at `3.25`) for rank-recovery benchmarking (`rho = 0.874/0.916`) and combined with verbatim Watkins et al. [25] internal homopairs.

[25] Watkins, N. E. Jr., Kennelly, W. J., Tsay, M. J., Tuin, A., Swenson, L., Lee, H.-R., Morosyuk, S., Hicks, D. A. & SantaLucia, J. Jr. (2011). Thermodynamic contributions of single internal rA·dA, rC·dC, rG·dG and rU·dT mismatches in RNA/DNA duplexes. *Nucleic Acids Research* **39**(5), 1894–1902. https://doi.org/10.1093/nar/gkq905
- *Depth:* `FULL_TEXT` (`PMC3061078` cached at `scratch/11_bridge_rna_biophysics/literature/text/watkins2011_rnadna_mismatch.txt`; all 32 Table 1 entries verified verbatim in `scripts/field_baselines_lib.py`).
- *Role:* SVD nearest-neighbor parameters for internal RNA/DNA homopair mismatches used in both the `CRISPRoff` baseline, zero-parameter `p12–14` extension, and UV-melting mechanistic benchmark (`rho = 0.608/0.636`).

[26] SantaLucia, J. Jr. & Hicks, D. (2004). The thermodynamics of DNA structural motifs. *Annual Review of Biophysics and Biomolecular Structure* **33**, 415–440. https://doi.org/10.1146/annurev.biophys.32.110601.141800
- *Depth:* `STANDARD_BACKGROUND` (canonical `DNA_NN4` unified nearest-neighbor table verified in `scripts/extract_biophysics_dev.py`).
- *Role:* Unified dsDNA nearest-neighbor melting parameters governing substrate duplex opening (and `Mathews2004` DNA parameters in `ViennaRNA`).

[27] Hiraizumi, M. et al. (2026). Structural mechanism governing the directionality of bridge recombination. *Nature* **658**(8134), 269–278. https://doi.org/10.1038/s41586-026-10903-y
- *Depth:* `FULL_TEXT` (`PMC13626964` cached at `scratch/cld319_bridge_rna_epistasis/literature/text/directionality2026_nature.md`).
- *Role:* Pre-TSE versus post-TSE `HSG` conformational ratchet, ~2,000-fold efficiency and conformational divergence between bent U-shaped insertion and linear X-shaped excision complexes (motivating strict IS621 insertion scoping).

[28] Sun, X. et al. (2026). IS110 transposon utilizes two mechanistically distinct RNA-guided transposition pathways. *Molecular Cell* **86**(14), 2692–2702.e6. https://doi.org/10.1016/j.molcel.2026.05.009
- *Depth:* `ABSTRACT_ONLY` (`PMID:42225062` cached at `scratch/11_bridge_rna_biophysics/literature/text/sun2026_molcell_is110_abstract.txt`).
- *Role:* Top-strand-dominant excision/insertion and truncated-`TBL` direct-transfer pathways in a *Caloranaerobacter azorensis* IS110 element; informs kinetic strand-exchange asymmetry and ortholog scope boundaries.

[29] Na, X. et al. (2026). A sequence–structure dual-match logic enables target recognition fidelity by an IS110 transposon. *bioRxiv*. https://doi.org/10.64898/2026.03.19.712850
- *Depth:* `ABSTRACT_ONLY` (cached at `scratch/cld319_bridge_rna_epistasis/literature/text/dual_match_is110_2026_biorxiv.md`).
- *Role:* Target-DNA 5′ GC-rich stem-loop structural gate in `ISPpu10`, distinguishing `IS621` from structure-gated IS110 relatives.

[30] Lorenz, R. et al. (2011). ViennaRNA Package 2.0. *Algorithms for Molecular Biology* **6**, 26. https://doi.org/10.1186/1748-7188-6-26
- *Depth:* `STANDARD_BACKGROUND` (software executed live via `ViennaRNA` v2.8.0; package requirement `>= 2.6`).
- *Role:* Partition-function ensemble folding, constrained loop unfolding ($\Delta G_{\text{open}}$ via `hc_add_up`) and base-pair probability computations.

[31] Mathews, D. H., Disney, M. D., Childs, J. L., Schroeder, S. J., Zuker, M. & Turner, D. H. (2004). Incorporating chemical modification constraints into a dynamic programming algorithm for prediction of RNA secondary structure. *Proceedings of the National Academy of Sciences of the United States of America* **101**(19), 7287–7292. https://doi.org/10.1073/pnas.0401799101
- *Depth:* `STANDARD_BACKGROUND` (energy parameter set `Turner2004` loaded explicitly in `ViennaRNA`).
- *Role:* Nearest-neighbor RNA secondary-structure energy parameters (`Turner2004`) used for all 177-nt and domain-level bridge RNA folding calculations.

*(Optional Methods/Discussion background reference if cited in `M3` for ensemble cellular RNA folding or NNDB: Turner, D. H. & Mathews, D. H. (2010). NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid secondary structure. *Nucleic Acids Research* **38**(Database issue), D280–D282. https://doi.org/10.1093/nar/gkp892 [`STANDARD_BACKGROUND`].)*
