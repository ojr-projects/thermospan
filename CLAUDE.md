# External Reviewer & Visual Craft Charter (`CLAUDE.md`) — `ThermoSpan` (`thermospan`)

> **Role:** External read-only statistical/domain auditor (**Claude Fable**) and Mode C visual/editorial/typesetting partner (**Claude Opus 5.5**) for **`ThermoSpan`**.
> This repository inherits its complete audit, visual craft, and Mode C typesetting standards via relative paths from the sibling monorepo:
> - [`../Multicollis-maximalis/CLAUDE.md`](../Multicollis-maximalis/CLAUDE.md) (Roles A1/A2, Read-Only Scope Rules, Steer Tagging, Visual Master & Mode C Rules)
> - [`../Multicollis-maximalis/docs/GOVERNANCE.md`](../Multicollis-maximalis/docs/GOVERNANCE.md) (§§5–7: Composite Craft, Process Diagram, De-Peppered Prose, `M6.5` Pre-Typeset Lint Gate & Vertically Centred Tables)

## Key Repo Boundaries
- **Frozen `v1.0.0` Read-Only Artifacts:** `splits/*`, `results/v03_*`, `results/audit2_*`, `results/audit3_*`, `scripts/run_confirmatory_eval.py`, `scripts/extract_biophysics_dev.py`, `scripts/eval_invivo_validation.py`, and `thermospan/weights/v03_go_frozen_models.json` are immutable confirmatory baselines (`AUDIT 1–3` cleared with `0` waivers).
- **Local Audit Ledger:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md) holds the complete `11_bridge_rna_biophysics` / `thermospan` steer history (`AUDIT 1A`/`1B`/`2`/`3`, `M0`, `M0.2`, `M1`) and receives subsequent `M5`–`M6.5` entries.
- **Read-Only Sibling References:** Oligo raw FASTQ/TSVs and cached 2024–2026 literature PDFs/texts reside at `../Multicollis-maximalis/scratch/11_bridge_rna_biophysics/` and `../Multicollis-maximalis/scratch/cld319_bridge_rna_epistasis/`.
- **Continuous Push & Scope Declaration:** Declare all read and unread files explicitly on every review pass, tag steers `[BLOCKING]` or `[WORDING]` (respecting `[WAIVED — O.J.R.]`), and stage/push explicit paths only.
