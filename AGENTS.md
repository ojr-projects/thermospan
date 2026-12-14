# Implementer Charter (`AGENTS.md`) — `ThermoSpan` (`thermospan`)

> **READ THIS FIRST** alongside [`STATUS.md`](STATUS.md) and the shared governance documents in the sibling monorepo (referenced strictly via relative paths):
> - [`../Multicollis-maximalis/docs/GOVERNANCE.md`](../Multicollis-maximalis/docs/GOVERNANCE.md) (Sections 5–8: Visual Craft, Mode C Manuscript Stages `M1`–`M7`, Deliverables & Git Hygiene)
> - [`../Multicollis-maximalis/AGENTS.md`](../Multicollis-maximalis/AGENTS.md) (Implementer Charter, Vibe Check report-back protocol, Baseline High-Competency Calibration)
> - [`../Multicollis-maximalis/docs/templates/`](../Multicollis-maximalis/docs/templates/) (`MANUSCRIPT_PREAMBLE.tex`, `FIGURE_SPEC_TEMPLATE.md`)

---

## 1. Track Identity, Origin & Shared Sibling Inputs
- **Project:** **`ThermoSpan`** (`thermospan`) — Dual-strand thermodynamic scoring and two-channel bacterial off-target scanning for IS621 bridge RNAs.
- **Origin:** Promoted as an independent publication/software repository from `../Multicollis-maximalis/workspaces/11_bridge_rna_biophysics/` at commit `2d5890e`.
- **Current Stage:** Mode C (`M2` first-round figures complete; paused for targeted visual upgrade replacing bar-chart overuse before `M3`–`M7`).
- **Sibling Read-Only Data & Audit Provenance:**
  - Raw oligo/FASTQ/literature caches remain read-only at `../Multicollis-maximalis/scratch/11_bridge_rna_biophysics/` and `../Multicollis-maximalis/scratch/cld319_bridge_rna_epistasis/`.
  - Local extracted audit history lives in [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md) (mirrored from `../Multicollis-maximalis/docs/audit/AUDIT_LOG.md`).

## 2. Frozen `v1.0.0` Immutability Boundary
All confirmatory runs cleared `AUDIT 1A`/`1B`/`2`/`3` with `0` waivers prior to promotion. **NEVER modify or overwrite:**
- `splits/*` (`target_splits.tsv`, `donor_splits.tsv`, `core_splits.tsv`, `SPLIT_PROTOCOL.md`, `PREREG_CONFIRMATORY.md`, `.vault_locked`, `VAL_DEV_OPENED.lock`, `VAULT_FINAL_OPENED.lock`)
- `results/v03_*`, `results/audit2_*`, `results/audit3_*`
- `scripts/run_confirmatory_eval.py`, `scripts/extract_biophysics_dev.py`, `scripts/eval_invivo_validation.py`
- `thermospan/weights/v03_go_frozen_models.json` (must remain byte-for-byte identical to `results/v03_go_frozen_models.json`)

## 3. Mode C Workflow & Visual/Prose Standards (`../Multicollis-maximalis/docs/GOVERNANCE.md` §§5–6)
- **Visual Craft (`M2` / `M5`):** Favour continuous landscapes, paired slopegraphs, precision–recall / ROC curves, 2D mismatch heatmaps, and dot-CI plots over repetitive bar charts; enforce the `~180 mm` composite standard, British English, Sentence case, plain scientific terminology, zero `e`-notation, and `#BDBDBD` hanging-indent Knuth–Plass DP legends (`scripts/figstyle.py`).
- **Repo-Only Process Diagram:** Keep `figures/process_governance.{pdf,png}` (`scripts/plot_process_governance.py`) strictly in the repository (never in `manuscript/` PDF or `Extended Data`).
- **Prose & Typesetting (`M3`–`M6.5`):** De-peppered narrative-first prose (`Motivation / Results / Conclusion` Abstract `200–250` words, author `Oliver J. Rimington`), standalone scientific `Methods` with zero vault/SHA256/hillclimbing/audit ritual, `Supplementary Note 1` for substantive caveats/fixes, closing exact-version AI declaration, and `tectonic`/XeLaTeX compilation verified page-by-page before `M7`.

## 4. Runtime, Testing & Git Discipline
- **Compute Cap:** Keep local jobs `<= 6–12` threads and `< 12 GB` RAM; run Python in the `chimera` environment (`conda/micromamba run -n chimera python3`) when `ViennaRNA`/`matplotlib` are needed.
- **Git Hygiene:** Stage explicit file paths (`git add -- <paths>`, never `git add -A` or `git commit -a`), verify no blob exceeds `50 MB`, and push to `origin main` automatically after every completed milestone.
- **Chat Report-Back:** Lead with high-level deltas, include clickable file links, and close research updates with the `Vibe Check` block (`AGENTS.md` §1).
