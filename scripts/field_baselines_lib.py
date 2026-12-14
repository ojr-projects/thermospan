#!/usr/bin/env python3
"""Reusable domain comparator helpers for 11_bridge_rna_biophysics.

Implements faithful, DEV-only/read-only comparators requested by AUDIT 1B:
  1. BridgeEvaluator v1.0.0 (Patel et al., bioRxiv May 2026; jayman1466/BridgeEvaluator):
       - RNA.fold(177-nt bRNA) MFE + RNAforester -r --score relative structural similarity
         against native IS621 (NATIVESQ / DOT_STRC).
       - Core-anchored leading-11-mer (7-bp LTG + 2-bp core + 2-bp RTG) Levenshtein/Hamming distance.
  2. CRISPRoff-adapted physical free-energy baseline (Alkan et al., Genome Biol 2018;
     Zhang et al., PNAS 2019; Sugimoto 1995/2000; Watkins 2011; SantaLucia 2004):
       dG_phys = dG_RNA:DNA(mm-aware) - dG_DNA:DNA + dG_open(ViennaRNA)
  3. Family-clustered bootstrap delta-R^2, wet-lab top-K CPM enrichment, and deterministic
     family-grouped GBDT helpers.
"""

from __future__ import annotations

import hashlib
import math
import subprocess
import textwrap
from typing import Iterable

import numpy as np
import RNA

IS621_NATIVESQ = (
    "AGTGCAGAGAAAATCGGCCAGTTTTCTCTGCCTGCAGTCCGCATGCCGTATCAGGCCTTGGGTTCTAACCTGT"
    "GACGTAGATTTATGCAGCGGACTGCCTTTCTCCCAAAGTGATAAACCGGACAGTATCATGGACCGGTTTTCCCGG"
    "TAATCCGTATTTACAAGGCTGGTTTCACT"
)
IS621_DOT_STRC = (
    "...(((((((((((......))))))))))).((((((((((.(((............(((((....))))).."
    "............))))).)))))))).........((((....(((.............((((((.....))))"
    ")...)...............)))..))))"
)

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
T_37C = 310.15

# SantaLucia (2004) DNA:DNA NN params (dH kcal/mol, dS cal/mol/K)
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

# Sugimoto et al. (1995) RNA:DNA Watson-Crick NN params (5'-RNA-3' / 3'-DNA-5', T for U)
R_DNA_NN1 = {
    "TT/AA": (-11.5, -36.4), "GT/CA": (-7.8, -21.6), "CT/GA": (-7.0, -19.7), "AT/TA": (-8.3, -23.9),
    "TG/AC": (-10.4, -28.4), "GG/CC": (-12.8, -31.9), "CG/GC": (-16.3, -47.1), "AG/TC": (-9.1, -23.5),
    "TC/AG": (-8.6, -22.9), "GC/CG": (-8.0, -17.1), "CC/GG": (-9.3, -23.2), "AC/TG": (-5.9, -12.3),
    "TA/AT": (-7.8, -23.2), "GA/CT": (-5.5, -13.5), "CA/GT": (-9.0, -26.1), "AA/TT": (-7.8, -21.9),
}
R_DNA_INIT = (1.9, -3.9)

# Watkins et al. (2011) Table 1 exact nearest-neighbor dG_37 (kcal/mol) for single internal
# rA:dA, rC:dC, rG:dG, rU:dT mismatches (written with T for U).
# 5'-flank -> mismatch dimers: key = (flank_rna_base, mismatch_rna_base, mismatch_dna_base) -> dG37
WATKINS_5P = {
    ("A", "A", "A"): 1.07, ("T", "A", "A"): 1.13, ("G", "A", "A"): 0.51, ("C", "A", "A"): 0.90,
    ("A", "C", "C"): 1.64, ("T", "C", "C"): 1.15, ("G", "C", "C"): 0.96, ("C", "C", "C"): 1.04,
    ("A", "G", "G"): 0.31, ("T", "G", "G"): 0.44, ("G", "G", "G"): -0.58, ("C", "G", "G"): 0.14,
    ("A", "T", "T"): 0.63, ("T", "T", "T"): 1.07, ("G", "T", "T"): 0.18, ("C", "T", "T"): 0.49,
}
# Mismatch -> 3'-flank dimers: key = (mismatch_rna_base, flank_rna_base, mismatch_dna_base) -> dG37
WATKINS_3P = {
    ("A", "A", "A"): 1.36, ("A", "T", "A"): 1.85, ("A", "G", "A"): 0.21, ("A", "C", "A"): 0.19,
    ("C", "A", "C"): 1.70, ("C", "T", "C"): 1.88, ("C", "G", "C"): 0.46, ("C", "C", "C"): 0.73,
    ("G", "A", "G"): 0.50, ("G", "T", "G"): 0.97, ("G", "G", "G"): -0.33, ("G", "C", "G"): -0.83,
    ("T", "A", "T"): 1.21, ("T", "T", "T"): 1.03, ("T", "G", "T"): 0.14, ("T", "C", "T"): -0.02,
}

# Sugimoto et al. (2000) single internal mismatch mean destabilization penalties (kcal/mol)
# preserving the published hierarchy: rG.dT >> rU.dG ~ rG.dG > rA.dG ~ rG.dA ~ rA.dC > ...
# Used for heteropair mismatches (and terminal positions lacking both flanking WC pairs).
SUGIMOTO2000_MM_PENALTY = {
    ("G", "T"): 0.20,   # stable wobble rG.dT
    ("T", "G"): 1.15,   # weaker wobble rU.dG
    ("G", "G"): 1.25,   # rG.dG fallback if terminal
    ("A", "G"): 1.55,
    ("G", "A"): 1.65,
    ("A", "C"): 1.75,
    ("U", "T"): 2.05,
    ("T", "T"): 2.05,
    ("A", "A"): 2.40,
    ("T", "C"): 2.45,
    ("C", "A"): 2.85,
    ("C", "T"): 3.05,
    ("C", "C"): 3.25,
}


def dg37(dh: float, ds: float) -> float:
    return dh - (T_37C / 1000.0) * ds


def revcomp(seq: str) -> str:
    return "".join(COMP[b] for b in reversed(seq))


def fold_of_family(fam: str, n_folds: int = 10) -> int:
    h = hashlib.sha256(fam.encode("utf-8")).digest()
    v = int.from_bytes(h[:4], "big")
    return int(v % n_folds)


def r2_score(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    sst = float(np.sum((y_true - np.mean(y_true)) ** 2))
    if sst <= 1e-30:
        return 0.0
    return float(1.0 - np.sum((y_true - y_pred) ** 2) / sst)


def family_bootstrap_delta_ci(
    y: np.ndarray,
    p_a: np.ndarray,
    p_b: np.ndarray,
    fams: list[str],
    mask: np.ndarray,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[float, float, float]:
    fam_to_rows: dict[str, list[int]] = {}
    for i, fam in enumerate(fams):
        if mask[i]:
            fam_to_rows.setdefault(fam, []).append(i)
    keys = sorted(fam_to_rows.keys())
    nf = len(keys)
    if nf < 2:
        return 0.0, 0.0, 0.0
    rng = np.random.default_rng(seed)
    deltas = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        draws = rng.integers(0, nf, size=nf)
        idx = []
        for d in draws:
            idx.extend(fam_to_rows[keys[int(d)]])
        arr = np.asarray(idx, dtype=np.int64)
        deltas[b] = r2_score(y[arr], p_a[arr]) - r2_score(y[arr], p_b[arr])
    pt = float(r2_score(y[mask], p_a[mask]) - r2_score(y[mask], p_b[mask]))
    return pt, float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))


def bridge_evaluator_score_brna(seq177: str, rnaforester_bin: str = "RNAforester") -> tuple[str, float, float]:
    """Exact BridgeEvaluator v1.0.0 structural score (`RNA.fold` MFE + `RNAforester -r --score`)."""
    RNA.params_load_RNA_Turner2004()
    db1, mfe = RNA.fold(seq177)
    payload = textwrap.dedent(
        f"""
        >x
        {seq177}
        {db1}
        >y
        {IS621_NATIVESQ}
        {IS621_DOT_STRC}
        """
    ).lstrip()
    proc = subprocess.run(
        [rnaforester_bin, "-r", "--score"],
        input=payload.encode("utf-8"),
        capture_output=True,
        check=True,
    )
    out = proc.stdout.decode("utf-8").strip()
    sim = float(out.splitlines()[-1].split()[0])
    return seq177, float(mfe), float(sim)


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


def _wc_dimer_dg(rna2: str) -> float:
    key = f"{rna2}/{COMP[rna2[0]]}{COMP[rna2[1]]}"
    h, s = R_DNA_NN1[key]
    return dg37(h, s)


def calc_rnadna_mm_aware(rna_strand: str, paired_dna_strand: str) -> float:
    """Sugimoto (1995) RNA:DNA NN duplex + Watkins (2011) Table 1 homopair MM + Sugimoto (2000) heteropair penalties.

    Both `rna_strand` (5'->3', U written as T) and `paired_dna_strand` (5'->3' complementary sense;
    i.e. Watson-Crick match requires paired_dna_strand[i] == COMP[rna_strand[i]]) have equal length.
    """
    assert len(rna_strand) == len(paired_dna_strand)
    L = len(rna_strand)
    # Start from matched Sugimoto (1995) duplex for the RNA sequence
    dg = dg37(*R_DNA_INIT)
    for i in range(L - 1):
        dg += _wc_dimer_dg(rna_strand[i : i + 2])

    # Identify mismatched positions (paired_dna_strand[i] != COMP[rna_strand[i]])
    mm_pos = [i for i in range(L) if paired_dna_strand[i] != COMP[rna_strand[i]]]
    for i in mm_pos:
        rb = rna_strand[i]
        db = paired_dna_strand[i]
        is_internal_wc_flanked = (
            0 < i < L - 1
            and (i - 1) not in mm_pos
            and (i + 1) not in mm_pos
        )
        if is_internal_wc_flanked and (rb, rb, db) in WATKINS_5P and (rb, rna_strand[i + 1], db) in WATKINS_3P:
            # Replace the two flanking Sugimoto-1995 WC dimers with Watkins-2011 Table 1 MM dimers
            wc_left = _wc_dimer_dg(rna_strand[i - 1 : i + 1])
            wc_right = _wc_dimer_dg(rna_strand[i : i + 2])
            mm_left = WATKINS_5P[(rna_strand[i - 1], rb, db)]
            mm_right = WATKINS_3P[(rb, rna_strand[i + 1], db)]
            dg += (mm_left + mm_right) - (wc_left + wc_right)
        else:
            # Terminal mismatch or heteropair mismatch: apply Sugimoto (2000) hierarchy penalty
            dg += SUGIMOTO2000_MM_PENALTY[(rb, db)]
    return float(dg)


def calc_crisproff_dg_components(dna11: str, loop11: str, dg_open_both: float) -> tuple[float, float, float, float]:
    """Return (dg_rnadna_mm_aware, dg_dnadna_tot, dg_open_both, dg_phys_total).

    Unfitted physical score is -dg_phys_total where:
      dg_phys_total = dg_rnadna_mm_aware - dg_dnadna_tot + dg_open_both
    Note: Lower (more negative) dg_phys_total => higher binding/recombination favorability (-dg_phys_total).
    """
    # Left arm (LTG/LDG): 5'-loop[:9]-3' pairs with bottom DNA strand comp(dna[:9])
    left_rna = loop11[:9]
    left_dna_paired = "".join(COMP[b] for b in dna11[:9])
    # Right arm (RTG/RDG): 5'-rc(loop[7:11])-3' pairs with top DNA strand dna[7:11]
    right_rna = revcomp(loop11[7:11])
    right_dna_paired = dna11[7:11]

    dg_rna = calc_rnadna_mm_aware(left_rna, left_dna_paired) + calc_rnadna_mm_aware(right_rna, right_dna_paired)
    dg_dna = calc_dnadna_dg(dna11[:9]) + calc_dnadna_dg(dna11[7:11])
    dg_phys = dg_rna - dg_dna + dg_open_both
    return float(dg_rna), float(dg_dna), float(dg_open_both), float(dg_phys)


def levenshtein(a: str, b: str) -> int:
    if a == b:
        return 0
    la, lb = len(a), len(b)
    dp = list(range(lb + 1))
    for i, ca in enumerate(a, 1):
        ndp = [i]
        for j, cb in enumerate(b, 1):
            cost = 0 if ca == cb else 1
            ndp.append(min(ndp[-1] + 1, dp[j] + 1, dp[j - 1] + cost))
        dp = ndp
    return dp[-1]


def top_k_enrichment_summary(
    y: np.ndarray,
    scores_dict: dict[str, np.ndarray],
    seed: int = 20261213,
) -> dict:
    """Compute practical wet-lab linear-CPM enrichment & dead-guide (CPM < 10) rejection."""
    cpm = np.maximum(0.0, np.power(10.0, y) - 1.0)
    is_dead = cpm < 10.0
    n = len(y)
    n10 = max(1, int(round(0.10 * n)))
    n20 = max(1, int(round(0.20 * n)))

    out: dict[str, dict] = {
        "n_mm0": int(n),
        "baseline_mean_cpm": float(np.mean(cpm)),
        "baseline_median_cpm": float(np.median(cpm)),
        "baseline_dead_guide_frac": float(np.mean(is_dead)),
        "methods": {},
    }

    rng = np.random.default_rng(seed)
    # 1,000 simulated wet-lab pools of size 20 candidate designs: pick Top-1 or Top-3
    pool_indices = np.array([rng.choice(n, size=20, replace=False) for _ in range(1000)])

    for name, sc in scores_dict.items():
        order = np.argsort(-sc)
        top10 = order[:n10]
        top20 = order[:n20]

        top1_cpm = []
        top3_cpm = []
        top1_dead = []
        top3_dead = []
        for idx20 in pool_indices:
            sub_ord = idx20[np.argsort(-sc[idx20])]
            top1_cpm.append(float(cpm[sub_ord[0]]))
            top1_dead.append(float(is_dead[sub_ord[0]]))
            top3_cpm.extend(cpm[sub_ord[:3]].tolist())
            top3_dead.extend(is_dead[sub_ord[:3]].tolist())

        out["methods"][name] = {
            "top10pct_mean_cpm": float(np.mean(cpm[top10])),
            "top10pct_fold_vs_random": float(np.mean(cpm[top10]) / max(1e-9, np.mean(cpm))),
            "top10pct_dead_frac": float(np.mean(is_dead[top10])),
            "top20pct_mean_cpm": float(np.mean(cpm[top20])),
            "top20pct_fold_vs_random": float(np.mean(cpm[top20]) / max(1e-9, np.mean(cpm))),
            "top20pct_dead_frac": float(np.mean(is_dead[top20])),
            "pool20_pick_top1_mean_cpm": float(np.mean(top1_cpm)),
            "pool20_pick_top1_fold_vs_random": float(np.mean(top1_cpm) / max(1e-9, np.mean(cpm))),
            "pool20_pick_top1_dead_frac": float(np.mean(top1_dead)),
            "pool20_pick_top3_mean_cpm": float(np.mean(top3_cpm)),
            "pool20_pick_top3_fold_vs_random": float(np.mean(top3_cpm) / max(1e-9, np.mean(cpm))),
            "pool20_pick_top3_dead_frac": float(np.mean(top3_dead)),
        }
    return out
