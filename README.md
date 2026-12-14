# ThermoSpan

**Dual-strand thermodynamic scoring, locus-level guide design, and two-channel bacterial off-target scanning for IS621 bridge RNAs.**

ThermoSpan is an interpretable biophysical single-index model (`299` thermodynamic features paired with a smooth floor-saturating cubic-spline link) predicting quantitative IS621 bridge RNA insertion efficiency across matched guides, single mismatches, and genome-wide off-target loci. For practical prokaryotic and gut-microbiome genome engineering—where IS621 avoids Cas9 double-strand-break lethality across scarless large-cargo insertions and failed cloning or conjugation rounds are costly—ThermoSpan cuts inactive matched guides from `~54%` to `1%–4%` while separately ranking canonical target-loop (`TBL`) safety margins and donor-loop (`DBL`) half-match hazards.

> **Host Scope Note:** `thermospan` accepts any bacterial genome FASTA, while empirical validation is currently limited to *Escherichia coli* (mesophilic ~37 °C IS621 insertion physics); non-*E. coli* bacterial hosts are scored zero-shot and remain unbenchmarked.

## Installation

Requires Python `>= 3.9`, `numpy`, and `ViennaRNA >= 2.6`:

```bash
pip install -e .
```

Verify the installation and CLI (`tests/test_thermospan.py` automatically checks `< 1e-8` numerical parity against frozen reference predictions when sibling development data are present):

```bash
python3 tests/test_thermospan.py
```

## Quick Start

### Design & rank guides for a target genomic locus (`thermospan design`)

Enumerates all `CT`-core recognition sites across `+` and `-` strands inside `--region contig:start-end` or `--target-seq <SEQ>`, scores on-target insertion efficiency, and runs a full-FASTA two-channel (`TBL` + `DBL`) off-target scan on the top on-target candidates:

```bash
thermospan design \
  --fasta genome.fna \
  --region contig1:10000-15000 \
  --top-on-target 25 \
  --top-k 10 \
  --format tsv
```

Or pass an unannotated target locus sequence directly (`--target-seq`) or run from Python:

```python
from thermospan import design_guides_fasta, format_design_tsv

res = design_guides_fasta("genome.fna", region="contig1:10000-15000", top_on_target=25, top_k=10)
print(format_design_tsv(res))
```

Rather than blending channels into an uncalibrated composite score, `thermospan design` outputs separate, transparent columns:

- Coordinates & guide sequences: `contig`, `start`, `end`, `core_start`, `strand`, `tbl11`, `tbl14`
- On-target efficiency & folding: `pred_log10_cpm_plus1`, `on_target_eta`, `fold_dg_open_both`, `warnings`
- Two-channel genomic triage: `max_tbl_offtarget_eta`, `tbl_safety_margin` (`on_target_eta - max_tbl_offtarget_eta`), `n_tbl_offtargets`, `max_dbl_offtarget_eta`, `n_dbl_offtargets`
- Non-dominated front flag: `pareto_optimal` (maximising `on_target_eta` and `tbl_safety_margin`)

### Score a single guide–substrate pair

```bash
thermospan score --dna11 GGGACCCCTAG --loop11 GGGACCCCTAG --mode target
```

```python
from thermospan import score_guide

res = score_guide("GGGACCCCTAG", "GGGACCCCTAG", mode="target")
print(res["pred_log10_cpm_plus1"], res["latent_eta"], res["warnings"])
```

### Two-channel bacterial genome off-target scan

Evaluates canonical target-binding (`TBL`) off-targets and donor-binding (`DBL`) half-match hazards across all genomic `CT`-core loci within Hamming distance `<= 4`:

```bash
thermospan scan \
  --fasta ecoli_genome.fna \
  --tbl14 GGGACCCCTAGGCA \
  --dbl14 ACAGTATCTTGTAT \
  --exclude-exact-tbl11
```

For constructs with programmed `7-bp` right-target guides (`14-bp` recognition), opt into the zero-parameter analytical `p12–14` thermodynamic extension via `--extended-14bp` *(experimental: degrades wild-type `4-bp` IS621 scans from `AUPRC 0.850` to `0.660` because native genomic off-targets mismatch at positions 12–14)*.

## Key Validated Results (`v1.0.0`, Frozen Held-Out Validation & Test Sets)

- **Matched guides:** Explains `67%–69%` of target variance and `73%` of donor variance (`72%–81%` of two-replicate Spearman–Brown reliability ceilings), outperforming link-matched mononucleotide (`+0.16` to `+0.21` $R^2$) and `BridgeEvaluator` structure/MFE baselines. Retrospective pool selection (`top-1/20`) enriches linear yield `5.85×` (target) and `5.30×` (donor), cutting inactive guides to `4.1%` and `1.1%`.
- **Single mismatches:** Achieves `0.40–0.41` $R^2$ (target) and `0.53–0.58` $R^2$ (donor), exceeding 455-feature gradient-boosted trees (`GBDT`) by `+0.09–0.11` with strict `95%` family-clustered confidence-interval superiority on frozen test sets *(note: `GBDT` retains a slight edge on matched donor guides, `0.768` vs `0.734`, while collapsing on target double mismatches, `-0.45` vs `-0.07`)*.
- **Mechanistic ground truth:** Frozen mismatch weights recover optical UV-melting thermodynamics (`Spearman ρ = 0.87–0.92` Sugimoto 2000; `0.61–0.64` Watkins/Sugimoto), positional sensitivity maps onto `PDB: 8WT6/8WT7/8WT8` cryo-EM contacts, and domain folding uncovers asymmetric *cis* cross-loop sequestration in donor loops.
- **Outcome-blind *E. coli* genome scanning:** Reaches `AUPRC = 0.850` (`47/50` top hits) on wild-type IS621 (`0.459` `BridgeEvaluator` 11-mer), leads `4-bp` programmed constructs (`0.148` pooled / `0.238` macro), and lifts `7-bp` programmed target precision to `0.358` (`AUROC = 0.994`) under the opt-in `14-bp` extension.

## Explicit Scope Boundaries

- **Bacterial host scope:** `thermospan` accepts any bacterial genome FASTA, while all empirical plasmid and genomic off-target benchmarks in `v1.0.0` are in *Escherichia coli* (mesophilic ~37 °C IS621 insertion physics); non-*E. coli* bacterial and gut-commensal hosts are scored zero-shot and remain unbenchmarked pending multi-phyla off-target coordinate datasets.
- Scoped specifically to **IS621 insertion** (not excision, `ISCro4`, `ISPpu10`, or human chromosomal `enIS621` editing, where zero-shot transfer fails across $n = 8$ human loci).
- Target double-mismatch predictions fail out-of-distribution (`R² = -0.071` on test).

## Repository Layout

- `thermospan/` — Installable Python package (`scorer.py`, `scanner.py`, `designer.py`, `cli.py`, bundled frozen weights)
- `tests/` — Parity, scoring, scanning, and CLI tests (`test_thermospan.py`)
- `scripts/` — Feature extraction, confirmatory evaluators, mechanistic/genomic analyses, and figure scripts
- `results/` — Frozen `v1.0.0` confirmatory JSONs, *E. coli* validations, and mechanistic outputs
- `splits/` — Family-disjoint train/validation/test partitions, preregistration protocol, and lockfiles
- `manuscript/` — Paper outline (`OUTLINE.md`), abstract figure specifications (`FIGURE_SPEC.md`), and bibliography (`REFERENCES_SEED.md`)
- `figures/` — Generated publication composites and repository process lifecycle diagram
- `docs/audit/` — External audit trail (`AUDIT_LOG.md`)
