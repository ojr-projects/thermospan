# Split & Vault Lock Protocol (`SPLIT_PROTOCOL.md`) — `11_bridge_rna_biophysics`

## 0. Vault Continuity & `DEV`-Reuse Disclosure
- **Inherited Vault Rule:** `11_bridge_rna_biophysics` reuses the **exact verbatim partition** locked in [`cld319_bridge_rna_epistasis/splits/SPLIT_PROTOCOL.md`](../../cld319_bridge_rna_epistasis/splits/SPLIT_PROTOCOL.md) (`2026-12-13T10:54:39Z`), rather than re-salting `MOESM3_ESM`. Re-salting would be a vault leak because it would reassign sequences inspected in `cld319` `DEV` into held-out splits.
- **Virgin Holdouts Preserved:** `VAL_DEV` (`4,190` Target / `4,117` Donor) and `VAULT_FINAL` (`4,194` Target / `6,217` Donor) remain **100% sealed and untouched**.
- **`DEV` Reuse Disclosure:** `DEV` (`9,016` Target / `10,603` Donor) was previously probed for `P-04` pairwise mismatch epistasis in `cld319` (establishing `R²_rep` ceilings and `B3_AdditiveSIM_54feat` baseline gaps at `mm=0` and `mm=1`). Therefore, all feature engineering and ablation selection in `11_bridge_rna_biophysics` remain strictly confined to `DEV` 10-fold family-disjoint CV with explicit disclosure, while `VAL_DEV`, `VAULT_FINAL`, and external 2026 *in vivo* cohorts serve as the independent evaluation gates.

---

## 1. Salt, Assignment Rule & Independence Unit
- **Single Immutable Salt:** `Multicollis-maximalis::cld319_bridge_rna_epistasis::v1`
- **Assignment Rule:** `bucket = int(sha256(f"{REPO_SALT}:{family_id}")[:16], 16) % 100`
  - `0..49` → `DEV` (~50%)
  - `50..74` → `VAL_DEV` (~25%, sealed until `AUDIT 1A && AUDIT 1B` pass)
  - `75..99` → `VAULT_FINAL` (~25%, sealed until `AUDIT 2` passes; single-shot)
1. **Target Screen (`Fig. 4C` + `4D` + `6D` + `4E`):** Connected components of the bipartite/mutant graph linking `Target` and `Target-binding Loop Specificity` across all `mm <= 2` rows (`9` programmable positions `{1..7, 10, 11}`). Cross-split `mm = 9` controls (`656` rows) are excluded so `0` `Target`, `TBL`, or `Barcode` cross splits.
2. **Donor Screen (`Fig. 5C` + `5D` + `5B`):** Connected components linking `Donor` and `Donor-binding Loop Specificity` across all `mm <= 2` rows (`0` shared `Donor`, `DBL`, or `Oligo ID` across splits; the `1,080` `mm=2` oligos belong to `4` indivisible multi-mutant backbone components).
3. **Core Mutants (`Fig. 4B`):** Grouped by `(LTG Core, RTG Core)` pair (`46` distinct pairs; `0` barcode overlap with `Fig. 4C`).

---

## 2. Split Sizes & Verified Copied SHA256 Manifest (Zero Outcome Information)

| Dataset | Split | Rows | Families | mm=0 | mm=1 | mm=2 | mm=9 |
|---|---|---:|---:|---:|---:|---:|---:|
| Target Screen (`4C`) | `DEV` | 9016 | 1531 | 3260 | 4598 | 930 | 228 |
| Target Screen (`4C`) | `VAL_DEV` | 4190 | 751 | 1554 | 2146 | 420 | 70 |
| Target Screen (`4C`) | `VAULT_FINAL` | 4194 | 734 | 1550 | 2148 | 450 | 46 |
| Donor Screen (`5C`) | `DEV` | 10603 | 2533 | 4202 | 5940 | 432 | 29 |
| Donor Screen (`5C`) | `VAL_DEV` | 4117 | 1285 | 1844 | 2267 | 0 | 6 |
| Donor Screen (`5C`) | `VAULT_FINAL` | 6217 | 1332 | 2422 | 3132 | 648 | 15 |
| Core Mutants (`4B`) | `DEV` | 735 | 21 | — | — | — | — |
| Core Mutants (`4B`) | `VAL_DEV` | 350 | 10 | — | — | — | — |
| Core Mutants (`4B`) | `VAULT_FINAL` | 525 | 15 | — | — | — | — |

- `splits/target_splits.tsv` SHA256: `43ddcd08abcfb402262e567c105a2f25181495bd145b9860c7d5b9a6bf162d65`
- `splits/donor_splits.tsv` SHA256: `5ecb30a01facaae8beda0e720cf95ca1f364f10bbe70cfa8133c618bc029833a`
- `splits/core_splits.tsv` SHA256: `bc7b5adce8c4ab66d4ebd0017c7a0756aafb74b445605492d1cc3fb529a850cc`

## 3. Parser Enforcement
Every real-data parser in `go_probe/` and `scripts/` MUST:
1. Verify `splits/.vault_locked` exists.
2. Exclude `VAL_DEV` and `VAULT_FINAL` on line 1 of row ingestion (`if split != "DEV" { continue }`) during `SANDBOX` and `AUDIT 1`.
