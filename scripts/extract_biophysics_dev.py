#!/usr/bin/env python3
"""DEV-only Biophysical Feature Extractor for 11_bridge_rna_biophysics.

Strict Vault Guard: asserts splits/.vault_locked exists and excludes VAL_DEV / VAULT_FINAL
on line 1 of row ingestion before reading any outcome or sequence.

Computes modular feature blocks:
  - B_54: exact cld319 54-feature positional mononucleotide + coarse mismatch baseline
  - F_CTRL: sequence composition, GC/homopolymer runs, Hamming from WT, promoter PWM
  - F_FOLD: ViennaRNA 177-nt bRNA ensemble MFE/EFE, hc_add_up dG_open, bpp loop occlusion, 31bp DNA MFE
  - F_RLOOP: Sugimoto (1995) RNA:DNA vs SantaLucia (2004) DNA:DNA dG37 + R-loop ddG + matched dinucleotides
  - F_HSG: quantitative p6/p7 handshake-guide partner cross-talk + 15 dinucleotide indicators
  - F_MM16: strand-exact 16-state (RNA, DNA) mismatch chemistry x position + flanking stacking context
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import RNA

REPO = Path("/home/oliver/code/Multicollis-maximalis")
WS = REPO / "workspaces" / "11_bridge_rna_biophysics"
RAW_PROC = REPO / "scratch" / "cld319_bridge_rna_epistasis" / "processed"
OUT_DIR = REPO / "scratch" / "11_bridge_rna_biophysics" / "processed"

WT_PREFIX = "AGTGCAGAGAAAATCGGCCAG"
WT_DBL73 = "CCCAAAGTGATAAACCGGACAGTATCATGGACCGGTTTTCCCGGTAATCCGTATTTGCAAGGTTGGTTTCACT"
WT_TARGET = "GGGACCCCTAG"
WT_DONOR = "ACAGTATCTTG"
PROG_POS = [0, 1, 2, 3, 4, 5, 6, 9, 10]
DNA_BASES = ("A", "C", "G", "T")

# Exact SantaLucia (2004) unified DNA:DNA NN params (dH kcal/mol, dS cal/mol/K) at 37 C (T=310.15 K)
T_37C = 310.15
DNA_NN4 = {
    "AA/TT": (-7.6, -21.3), "TT/AA": (-7.6, -21.3),
    "AT/TA": (-7.2, -20.4), "TA/AT": (-7.2, -21.3),
    "CA/GT": (-8.5, -22.7), "TG/AC": (-8.5, -22.7),
    "GT/CA": (-8.4, -22.4), "AC/TG": (-8.4, -22.4),
    "CT/GA": (-7.8, -21.0), "AG/TC": (-7.8, -21.0),
    "GA/CT": (-8.2, -22.2), "TC/AG": (-8.2, -22.2),
    "CG/GC": (-10.6, -27.2), "GC/CG": (-9.8, -24.4),
    "GG/CC": (-8.0, -19.9), "CC/GG": (-8.0, -19.9),
}
DNA_INIT = (0.2, -5.7)
DNA_INIT_AT = (2.2, 6.9)

# Exact Sugimoto et al. (1995) RNA:DNA hybrid NN params (5'-RNA-3' / 3'-DNA-5', T substituted for U)
R_DNA_NN1 = {
    "TT/AA": (-11.5, -36.4), "GT/CA": (-7.8, -21.6), "CT/GA": (-7.0, -19.7), "AT/TA": (-8.3, -23.9),
    "TG/AC": (-10.4, -28.4), "GG/CC": (-12.8, -31.9), "CG/GC": (-16.3, -47.1), "AG/TC": (-9.1, -23.5),
    "TC/AG": (-8.6, -22.9), "GC/CG": (-8.0, -17.1), "CC/GG": (-9.3, -23.2), "AC/TG": (-5.9, -12.3),
    "TA/AT": (-7.8, -23.2), "GA/CT": (-5.5, -13.5), "CA/GT": (-9.0, -26.1), "AA/TT": (-7.8, -21.9),
}
R_DNA_INIT = (1.9, -3.9)

DINUCS_16 = [a + b for a in DNA_BASES for b in DNA_BASES]

# All 12 non-canonical RNA:DNA pair codes (RNA base 'U' for T, DNA base 'T')
MM_PAIRS_12 = [
    "rG:dT", "rT:dG", "rA:dC", "rC:dA",
    "rA:dG", "rG:dA", "rA:dA", "rG:dG",
    "rC:dC", "rT:dC", "rC:dT", "rT:dT",
]
MM_PAIR_TO_IDX = {k: idx for idx, k in enumerate(MM_PAIRS_12)}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def dg37(dh: float, ds: float) -> float:
    return dh - (T_37C / 1000.0) * ds


def revcomp(seq: str) -> str:
    return "".join(COMP[b] for b in reversed(seq))


def calc_dnadna_dg(seq: str) -> float:
    dh, ds = DNA_INIT
    for end in (seq[0], seq[-1]):
        if end in ("A", "T"):
            dh += DNA_INIT_AT[0]
            ds += DNA_INIT_AT[1]
    for i in range(len(seq) - 1):
        key = f"{seq[i:i+2]}/{COMP[seq[i]]}{COMP[seq[i+1]]}"
        h, s = DNA_NN4[key]
        dh += h
        ds += s
    return dg37(dh, ds)


def calc_rnadna_dg(rna_seq_t: str) -> float:
    dh, ds = R_DNA_INIT
    for i in range(len(rna_seq_t) - 1):
        key = f"{rna_seq_t[i:i+2]}/{COMP[rna_seq_t[i]]}{COMP[rna_seq_t[i+1]]}"
        h, s = R_DNA_NN1[key]
        dh += h
        ds += s
    return dg37(dh, ds)


def assert_vault_locked() -> None:
    lock_file = WS / "splits" / ".vault_locked"
    if not lock_file.exists():
        raise RuntimeError(f"Vault lock missing: {lock_file}")


def load_dev_splits(split_path: Path) -> dict[str, tuple[str, str]]:
    dev: dict[str, tuple[str, str]] = {}
    with split_path.open() as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            if r["split"] != "DEV":
                continue  # Strict Line-1 Vault Guard
            dev[r["id"]] = (r["family_id"], r["split"])
    return dev


def _fold_brna_task(args: tuple[str, str]) -> tuple[str, list[float]]:
    """Compute ViennaRNA 177-nt MFE, EFE, ensemble diversity, dG_open, and bpp loop occlusion."""
    RNA.params_load_RNA_Turner2004()
    seq, screen = args
    n = len(seq)
    assert n == 177

    if screen == "target":
        left_0 = list(range(49, 58))
        right_0 = list(range(73, 82))
        prog_0 = [49, 50, 51, 52, 53, 54, 55, 76, 77]
        core_0 = [56, 57, 78, 79]
        hsg_0 = [80, 81]
        scaf_0 = list(range(33, 49)) + list(range(58, 73)) + list(range(82, 98))
        other_loop_0 = list(range(122, 130)) + list(range(156, 167))
    else:
        left_0 = list(range(122, 130))
        right_0 = list(range(156, 167))
        prog_0 = [122, 123, 124, 125, 126, 127, 128, 161, 162]
        core_0 = [129, 163, 164]
        hsg_0 = [165, 166]
        scaf_0 = list(range(108, 122)) + list(range(130, 156)) + list(range(167, 177))
        other_loop_0 = list(range(49, 58)) + list(range(73, 82))

    both_0 = left_0 + right_0
    both_set_1 = {p + 1 for p in both_0}
    scaf_set_1 = {p + 1 for p in scaf_0}
    other_set_1 = {p + 1 for p in other_loop_0}

    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, efe = fc.pf()
    ed = fc.mean_bp_distance()
    bpp = fc.bpp()

    def constrained_efe(pos_list_0: list[int]) -> float:
        fc_c = RNA.fold_compound(seq)
        for p0 in pos_list_0:
            fc_c.hc_add_up(p0 + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
        _, mfe_c = fc_c.mfe()
        fc_c.exp_params_rescale(mfe_c)
        _, efe_c = fc_c.pf()
        return efe_c

    efe_open_both = constrained_efe(both_0)
    efe_open_left = constrained_efe(left_0)
    efe_open_right = constrained_efe(right_0)
    efe_open_hsg = constrained_efe(hsg_0)

    p_pair_1 = [0.0] * (n + 1)
    p_unp_1 = [0.0] * (n + 1)
    p_int = 0.0
    p_scaf = 0.0
    p_other = 0.0

    for i1 in range(1, n + 1):
        row = bpp[i1]
        s = 0.0
        for j1 in range(i1 + 1, n + 1):
            pij = row[j1]
            if pij > 0.0:
                s += pij
        p_pair_1[i1] += s
        for j1 in range(1, i1):
            pji = bpp[j1][i1]
            if pji > 0.0:
                p_pair_1[i1] += pji
        p_unp_1[i1] = max(0.0, 1.0 - p_pair_1[i1])

    for i1 in both_set_1:
        for j1 in range(1, n + 1):
            if j1 == i1:
                continue
            pij = bpp[i1][j1] if i1 < j1 else bpp[j1][i1]
            if pij <= 0.0:
                continue
            if j1 in both_set_1:
                p_int += pij
            elif j1 in scaf_set_1:
                p_scaf += pij
            elif j1 in other_set_1:
                p_other += pij

    nb = float(len(both_0))
    scaf_pair_mean = sum(p_pair_1[p + 1] for p in scaf_0) / float(len(scaf_0))
    punp_both = [p_unp_1[p + 1] for p in both_0]
    punp_left = [p_unp_1[p + 1] for p in left_0]
    punp_right = [p_unp_1[p + 1] for p in right_0]
    punp_core = [p_unp_1[p + 1] for p in core_0]
    punp_hsg = [p_unp_1[p + 1] for p in hsg_0]
    punp_prog = [p_unp_1[p + 1] for p in prog_0]

    feats = [
        mfe,
        efe,
        mfe - efe,
        ed,
        efe_open_both - efe,
        efe_open_left - efe,
        efe_open_right - efe,
        efe_open_hsg - efe,
        sum(punp_both) / nb,
        min(punp_both),
        sum(punp_left) / float(len(punp_left)),
        sum(punp_right) / float(len(punp_right)),
        sum(punp_core) / float(len(punp_core)),
        sum(punp_hsg) / float(len(punp_hsg)),
        p_int / nb,
        p_scaf / nb,
        p_other / nb,
        scaf_pair_mean,
    ] + punp_prog
    return seq, feats


def _fold_dna31_task(seq: str) -> tuple[str, list[float]]:
    RNA.params_load_DNA_Mathews2004()
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, efe = fc.pf()
    return seq, [mfe, efe]


def max_homopolymer(seq: str) -> tuple[int, int, int, int, int]:
    cur = 1
    best = 1
    best_b = {b: 0 for b in DNA_BASES}
    best_b[seq[0]] = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
        else:
            cur = 1
        if cur > best:
            best = cur
        if cur > best_b[seq[i]]:
            best_b[seq[i]] = cur
    return best, int(best_b["A"] >= 4), int(best_b["C"] >= 4), int(best_b["G"] >= 4), int(best_b["T"] >= 4)


def promoter_score(seq31: str) -> tuple[float, float]:
    """Simple E. coli sigma70 -10 (TATAAT) & -35 (TTGACA) best-window match counts."""
    m10 = "TATAAT"
    m35 = "TTGACA"
    b10 = max(sum(seq31[i + k] == m10[k] for k in range(6)) for i in range(len(seq31) - 5))
    b35 = max(sum(seq31[i + k] == m35[k] for k in range(6)) for i in range(len(seq31) - 5))
    return float(b10) / 6.0, float(b35) / 6.0


def build_feature_names() -> tuple[list[str], dict[str, list[int]]]:
    names: list[str] = []
    blocks: dict[str, list[int]] = {}

    def add_block(bname: str, cols: list[str]) -> None:
        start = len(names)
        names.extend(cols)
        blocks[bname] = list(range(start, len(names)))

    # B_54: exact cld319 54-col ordering
    b54_cols = []
    for g in range(9):
        for tag in ("is_mm", "is_wobble", "is_purine", "dna_A", "dna_C", "dna_G"):
            b54_cols.append(f"b54_g{g}_{tag}")
    add_block("B_54", b54_cols)

    # F_CTRL: sequence composition & promoter controls
    add_block("F_CTRL", [
        "ctrl_gc_all9", "ctrl_gc_left7", "ctrl_gc_right2",
        "ctrl_max_homopol", "ctrl_polyA4", "ctrl_polyC4", "ctrl_polyG4", "ctrl_polyT4",
        "ctrl_hamm_wt_dna", "ctrl_hamm_wt_loop",
        "ctrl_prom_m10", "ctrl_prom_m35",
    ])

    # F_FOLD: 27 ViennaRNA structural & occlusion features
    add_block("F_FOLD", [
        "fold_mfe", "fold_efe", "fold_mfe_minus_efe", "fold_ens_div",
        "fold_dg_open_both", "fold_dg_open_left", "fold_dg_open_right", "fold_dg_open_hsg",
        "fold_punp_mean", "fold_punp_min", "fold_punp_left", "fold_punp_right",
        "fold_punp_core", "fold_punp_hsg",
        "fold_p_pair_int", "fold_p_pair_scaf", "fold_p_pair_other_loop", "fold_scaf_stem_prob",
    ] + [f"fold_punp_pos{g}" for g in range(9)] + ["fold_dna31_mfe", "fold_dna31_efe"])

    # F_RLOOP: Sugimoto/SantaLucia thermodynamics + matched dinucleotide stacking
    rloop_cols = [
        "rloop_dg_rnadna_left", "rloop_dg_rnadna_right", "rloop_dg_rnadna_tot",
        "rloop_dg_dnadna_left", "rloop_dg_dnadna_right", "rloop_dg_dnadna_tot",
        "rloop_ddg_left", "rloop_ddg_right", "rloop_ddg_tot",
        "rloop_dg_rnadna_arm_diff",
    ]
    rloop_cols += [f"rloop_dinuc_{di}" for di in DINUCS_16]
    # Adjacent matched step indicators for left arm steps 0..5 + right arm step (9,10) = 7 steps x 15 (drop TT ref -> 15) = 105?
    # Wait: use full 16 per step with ridge (L2 handles collinearity cleanly) + core boundaries (p6p7, p7c8, c9p10, p10p11) -> 8 steps x 16 = 128
    # Actually 6 left steps (p1p2..p6p7) + 1 right step (p10p11) = 7 steps x 16 = 112 cols
    for step_idx in range(7):
        for di in DINUCS_16:
            rloop_cols.append(f"rloop_step{step_idx}_{di}")
    add_block("F_RLOOP", rloop_cols)

    # F_HSG: handshake-guide cross-talk & p6p7 context
    hsg_cols = [
        "hsg_p6_match_partner", "hsg_p7_match_partner", "hsg_p6p7_both_match",
        "hsg_wc_bonds_vs_partner", "hsg_p6_purine", "hsg_p7_purine",
    ] + [f"hsg_p6p7_{di}" for di in DINUCS_16[:-1]]
    add_block("F_HSG", hsg_cols)

    # F_MM16: strand-exact 12 mismatch chemistries + position x 12 + flanking stacking context
    mm16_cols = [f"mm16_global_{p}" for p in MM_PAIRS_12]
    for g in range(9):
        for p in MM_PAIRS_12:
            mm16_cols.append(f"mm16_g{g}_{p}")
    mm16_cols += [
        "mm16_flank_5p_gc", "mm16_flank_3p_gc", "mm16_flank_both_gc", "mm16_flank_both_at",
        "mm16_local3bp_dnadna_dg", "mm16_core_adjacent",
        "mm16_arm_distal_end", "mm16_wobble_exact_rGdT", "mm16_wobble_exact_rUdG",
    ]
    add_block("F_MM16", mm16_cols)

    return names, blocks


def extract_screen(screen: str, raw_tsv: Path, split_tsv: Path, out_tsv: Path) -> tuple[int, dict[str, list[int]], list[str]]:
    t0 = time.time()
    dev_map = load_dev_splits(split_tsv)
    rows_meta = []
    uniq_brna: dict[str, None] = {}
    uniq_dna31: dict[str, None] = {}

    is_target = screen == "target"
    id_col = "Barcode" if is_target else "Oligo ID"
    dna_col = "Target" if is_target else "Donor"
    loop_col = "Target-binding Loop Specificity" if is_target else "Donor-binding Loop Specificity"
    mm_col = "Target/TBL Mismatches" if is_target else "Donor/DBL Mismatches"
    wt_dna = WT_TARGET if is_target else WT_DONOR
    partner_p6p7 = WT_DONOR[5:7] if is_target else WT_TARGET[5:7]

    with raw_tsv.open() as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            rid = r[id_col]
            if rid not in dev_map:
                continue  # Strict Line-1 Vault Guard: VAL_DEV and VAULT_FINAL excluded!
            fam, sp = dev_map[rid]
            dna = r[dna_col]
            loop = r[loop_col]
            mm = int(r[mm_col])
            y = float(r["Read Abundance - log10(CPM+1)"])
            oligo = r["Oligo"]

            i_brna = oligo.find(WT_PREFIX)
            assert i_brna >= 0, f"Missing WT_PREFIX in {rid}"
            if is_target:
                brna_177 = oligo[i_brna : i_brna + 104] + WT_DBL73
                assert brna_177[49:58] == loop[:9], (rid, brna_177[49:58], loop[:9])
                assert brna_177[76:80] == revcomp(loop[7:11]), (rid, brna_177[76:80], loop[7:11])
            else:
                brna_177 = oligo[i_brna : i_brna + 177]
                assert brna_177.endswith("TGGTTTCACT"), (rid, brna_177[-12:])
                assert brna_177[122:130] == loop[:8], (rid, brna_177[122:130], loop[:8])
                assert brna_177[161:165] == revcomp(loop[7:11]), (rid, brna_177[161:165], loop[7:11])
            assert len(brna_177) == 177

            j_dna = oligo.find(dna)
            assert j_dna >= 10 and j_dna + 21 <= len(oligo), f"DNA flank missing for {rid}"
            dna31 = oligo[j_dna - 10 : j_dna + 21]
            assert len(dna31) == 31 and dna31[10:21] == dna

            uniq_brna[brna_177] = None
            uniq_dna31[dna31] = None
            rows_meta.append((rid, fam, dna, loop, mm, y, brna_177, dna31))

    print(f"[{screen}] Loaded {len(rows_meta)} DEV rows | {len(uniq_brna)} unique 177nt bRNAs | {len(uniq_dna31)} unique 31bp DNAs in {time.time()-t0:.1f}s")

    t1 = time.time()
    brna_tasks = [(seq, screen) for seq in uniq_brna.keys()]
    brna_cache: dict[str, list[float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, feats in ex.map(_fold_brna_task, brna_tasks, chunksize=64):
            brna_cache[seq] = feats
    dna_cache: dict[str, list[float]] = {}
    with ProcessPoolExecutor(max_workers=6) as ex:
        for seq, feats in ex.map(_fold_dna31_task, list(uniq_dna31.keys()), chunksize=64):
            dna_cache[seq] = feats
    print(f"[{screen}] ViennaRNA folding done in {time.time()-t1:.1f}s")

    feat_names, blocks = build_feature_names()
    dinuc_idx = {di: idx for idx, di in enumerate(DINUCS_16)}
    p6p7_idx = {di: idx for idx, di in enumerate(DINUCS_16[:-1])}

    with out_tsv.open("w", newline="") as out_f:
        wr = csv.writer(out_f, delimiter="\t")
        wr.writerow(["id", "family_id", "dna", "loop", "mm", "y"] + feat_names)

        for rid, fam, dna, loop, mm, y, brna_177, dna31 in rows_meta:
            row_feats = [0.0] * len(feat_names)

            # 1. B_54 exact cld319 features
            off_b54 = blocks["B_54"][0]
            for g, pos in enumerate(PROG_POS):
                db, lb = dna[pos], loop[pos]
                o = off_b54 + g * 6
                if db != lb:
                    row_feats[o + 0] = 1.0
                if (db == "G" and lb == "A") or (db == "T" and lb == "C"):
                    row_feats[o + 1] = 1.0
                if (db in ("A", "G")) and (lb in ("T", "C")):
                    row_feats[o + 2] = 1.0
                if db == "A":
                    row_feats[o + 3] = 1.0
                elif db == "C":
                    row_feats[o + 4] = 1.0
                elif db == "G":
                    row_feats[o + 5] = 1.0

            # 2. F_CTRL
            off_c = blocks["F_CTRL"][0]
            loop9 = "".join(loop[pos] for pos in PROG_POS)
            dna9 = "".join(dna[pos] for pos in PROG_POS)
            mh, pA4, pC4, pG4, pT4 = max_homopolymer(loop)
            pm10, pm35 = promoter_score(dna31)
            ctrl_vals = [
                sum(b in ("G", "C") for b in loop9) / 9.0,
                sum(b in ("G", "C") for b in loop[:7]) / 7.0,
                sum(b in ("G", "C") for b in loop[9:11]) / 2.0,
                float(mh) / 11.0,
                float(pA4), float(pC4), float(pG4), float(pT4),
                sum(dna[k] != wt_dna[k] for k in PROG_POS) / 9.0,
                sum(loop[k] != wt_dna[k] for k in PROG_POS) / 9.0,
                pm10, pm35,
            ]
            for idx_c, v in enumerate(ctrl_vals):
                row_feats[off_c + idx_c] = v

            # 3. F_FOLD
            off_f = blocks["F_FOLD"][0]
            fold_vals = brna_cache[brna_177] + dna_cache[dna31]
            assert len(fold_vals) == len(blocks["F_FOLD"])
            for idx_f, v in enumerate(fold_vals):
                row_feats[off_f + idx_f] = v

            # 4. F_RLOOP (use loop sequence for RNA guide hybrid strand orientation!)
            off_r = blocks["F_RLOOP"][0]
            left_rna = loop[:9]          # 5'-LTG-3' pairs with bottom DNA strand
            right_rna = revcomp(loop[7:11])  # 5'-RTG-3' pairs with top DNA strand (4 nt: rc(loop[7:11]))
            dg_rna_l = calc_rnadna_dg(left_rna)
            dg_rna_r = calc_rnadna_dg(right_rna)
            dg_dna_l = calc_dnadna_dg(dna[:9])
            dg_dna_r = calc_dnadna_dg(dna[7:11])
            ddg_l = dg_rna_l - dg_dna_l
            ddg_r = dg_rna_r - dg_dna_r
            rloop_scalars = [
                dg_rna_l, dg_rna_r, dg_rna_l + dg_rna_r,
                dg_dna_l, dg_dna_r, dg_dna_l + dg_dna_r,
                ddg_l, ddg_r, ddg_l + ddg_r,
                dg_rna_l - dg_rna_r,
            ]
            for idx_r, v in enumerate(rloop_scalars):
                row_feats[off_r + idx_r] = v
            # Matched RNA-strand dinucleotide counts (7 steps in programmable guide: 6 in LTG p1..p7 + 1 in RTG rc(p10..p11))
            steps_rna = [left_rna[k:k+2] for k in range(6)] + [revcomp(loop[9:11])]
            for step_idx, di in enumerate(steps_rna):
                d_i = dinuc_idx[di]
                row_feats[off_r + 10 + d_i] += 1.0 / 7.0
                row_feats[off_r + 10 + 16 + step_idx * 16 + d_i] = 1.0

            # 5. F_HSG
            off_h = blocks["F_HSG"][0]
            p6 = loop[5]
            p7 = loop[6]
            m6 = float(p6 == partner_p6p7[0])
            m7 = float(p7 == partner_p6p7[1])
            m67 = float(m6 > 0 and m7 > 0)
            wc_bonds = float(
                (3 if (p6 == partner_p6p7[0] and p6 in ("G", "C")) else (2 if p6 == partner_p6p7[0] else 0)) +
                (3 if (p7 == partner_p6p7[1] and p7 in ("G", "C")) else (2 if p7 == partner_p6p7[1] else 0))
            ) / 6.0
            h_scalars = [
                m6, m7, m67, wc_bonds,
                float(p6 in ("A", "G")), float(p7 in ("A", "G")),
            ]
            for idx_h, v in enumerate(h_scalars):
                row_feats[off_h + idx_h] = v
            p67_key = p6 + p7
            if p67_key in p6p7_idx:
                row_feats[off_h + 6 + p6p7_idx[p67_key]] = 1.0

            # 6. F_MM16 (strand-exact RNA:DNA pair orientation!)
            off_m = blocks["F_MM16"][0]
            mm_flank_offset = off_m + 12 + 9 * 12
            n_mm_obs = 0
            for g, pos in enumerate(PROG_POS):
                db, lb = dna[pos], loop[pos]
                if db == lb:
                    continue
                n_mm_obs += 1
                if pos <= 6:
                    # LTG/LDG: RNA base is Loop[pos], paired DNA strand is comp(DNA[pos])
                    r_base = lb
                    d_base = COMP[db]
                else:
                    # RTG/RDG: RNA base is comp(Loop[pos]), paired DNA strand is DNA[pos]
                    r_base = COMP[lb]
                    d_base = db
                pair_code = f"r{r_base}:d{d_base}"
                p_i = MM_PAIR_TO_IDX[pair_code]
                row_feats[off_m + p_i] += 1.0
                row_feats[off_m + 12 + g * 12 + p_i] = 1.0

                # Flanking stacking context around pos inside dna31 (pos in 11bp -> j=10+pos in dna31)
                j31 = 10 + pos
                f5 = dna31[j31 - 1]
                f3 = dna31[j31 + 1]
                gc5 = float(f5 in ("G", "C"))
                gc3 = float(f3 in ("G", "C"))
                row_feats[mm_flank_offset + 0] += gc5
                row_feats[mm_flank_offset + 1] += gc3
                row_feats[mm_flank_offset + 2] += float(gc5 > 0 and gc3 > 0)
                row_feats[mm_flank_offset + 3] += float(gc5 == 0 and gc3 == 0)
                row_feats[mm_flank_offset + 4] += calc_dnadna_dg(dna31[j31 - 1 : j31 + 2])
                if pos in (6, 9):
                    row_feats[mm_flank_offset + 5] += 1.0
                if pos in (0, 10):
                    row_feats[mm_flank_offset + 6] += 1.0
                if pair_code == "rG:dT":
                    row_feats[mm_flank_offset + 7] += 1.0
                if pair_code == "rT:dG":
                    row_feats[mm_flank_offset + 8] += 1.0

            wr.writerow([rid, fam, dna, loop, mm, f"{y:.8f}"] + [f"{v:.6f}" for v in row_feats])

    return len(rows_meta), blocks, feat_names


def main() -> None:
    assert_vault_locked()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    n_t, blocks, feat_names = extract_screen(
        "target",
        RAW_PROC / "target_4c_mismatches.tsv",
        WS / "splits" / "target_splits.tsv",
        OUT_DIR / "target_dev_biophys.tsv",
    )
    n_d, _, _ = extract_screen(
        "donor",
        RAW_PROC / "donor_5c_mismatches.tsv",
        WS / "splits" / "donor_splits.tsv",
        OUT_DIR / "donor_dev_biophys.tsv",
    )
    manifest = {
        "n_target_dev": n_t,
        "n_donor_dev": n_d,
        "n_features": len(feat_names),
        "blocks": blocks,
        "feature_names": feat_names,
    }
    (OUT_DIR / "feature_blocks.json").write_text(json.dumps(manifest, indent=2))
    print(f"DONE: Target DEV={n_t}, Donor DEV={n_d}, total features={len(feat_names)}")


if __name__ == "__main__":
    main()
