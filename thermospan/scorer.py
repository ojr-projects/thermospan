"""Frozen Hero_v02 biophysical feature extractor and single-index scorer (IS621)."""

from __future__ import annotations

import json
import pathlib
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np
import RNA

COMP_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
DNA_BASES = ("A", "C", "G", "T")
DINUCS_16 = [a + b for a in DNA_BASES for b in DNA_BASES]
PROG_POS = (0, 1, 2, 3, 4, 5, 6, 9, 10)
MM_PAIRS_12 = (
    "rG:dT", "rT:dG", "rA:dC", "rC:dA", "rA:dG", "rG:dA",
    "rA:dA", "rG:dG", "rC:dC", "rT:dC", "rC:dT", "rT:dT",
)
MM_PAIR_TO_IDX = {k: i for i, k in enumerate(MM_PAIRS_12)}
WT_TARGET, WT_DONOR, T_37C = "GGGACCCCTAG", "ACAGTATCTTG", 310.15

DNA_NN4 = {
    "AA/TT": (-7.6, -21.3), "TT/AA": (-7.6, -21.3), "AT/TA": (-7.2, -20.4), "TA/AT": (-7.2, -21.3),
    "CA/GT": (-8.5, -22.7), "TG/AC": (-8.5, -22.7), "GT/CA": (-8.4, -22.4), "AC/TG": (-8.4, -22.4),
    "CT/GA": (-7.8, -21.0), "AG/TC": (-7.8, -21.0), "GA/CT": (-8.2, -22.2), "TC/AG": (-8.2, -22.2),
    "CG/GC": (-10.6, -27.2), "GC/CG": (-9.8, -24.4), "GG/CC": (-8.0, -19.9), "CC/GG": (-8.0, -19.9),
}
R_DNA_NN1 = {
    "TT/AA": (-11.5, -36.4), "GT/CA": (-7.8, -21.6), "CT/GA": (-7.0, -19.7), "AT/TA": (-8.3, -23.9),
    "TG/AC": (-10.4, -28.4), "GG/CC": (-12.8, -31.9), "CG/GC": (-16.3, -47.1), "AG/TC": (-9.1, -23.5),
    "TC/AG": (-8.6, -22.9), "GC/CG": (-8.0, -17.1), "CC/GG": (-9.3, -23.2), "AC/TG": (-5.9, -12.3),
    "TA/AT": (-7.8, -23.2), "GA/CT": (-5.5, -13.5), "CA/GT": (-9.0, -26.1), "AA/TT": (-7.8, -21.9),
}
WATKINS_5P = {
    ("A", "A", "A"): 1.07, ("T", "A", "A"): 1.13, ("G", "A", "A"): 0.51, ("C", "A", "A"): 0.90,
    ("A", "C", "C"): 1.64, ("T", "C", "C"): 1.15, ("G", "C", "C"): 0.96, ("C", "C", "C"): 1.04,
    ("A", "G", "G"): 0.31, ("T", "G", "G"): 0.44, ("G", "G", "G"): -0.58, ("C", "G", "G"): 0.14,
    ("A", "T", "T"): 0.63, ("T", "T", "T"): 1.07, ("G", "T", "T"): 0.18, ("C", "T", "T"): 0.49,
}
WATKINS_3P = {
    ("A", "A", "A"): 1.36, ("A", "T", "A"): 1.85, ("A", "G", "A"): 0.21, ("A", "C", "A"): 0.19,
    ("C", "A", "C"): 1.70, ("C", "T", "C"): 1.88, ("C", "G", "C"): 0.46, ("C", "C", "C"): 0.73,
    ("G", "A", "G"): 0.50, ("G", "T", "G"): 0.97, ("G", "G", "G"): -0.33, ("G", "C", "G"): -0.83,
    ("T", "A", "T"): 1.21, ("T", "T", "T"): 1.03, ("T", "G", "T"): 0.14, ("T", "C", "T"): -0.02,
}
SUGIMOTO2000_MM = {
    ("G", "T"): 0.20, ("T", "G"): 1.15, ("G", "G"): 1.25, ("A", "G"): 1.55, ("G", "A"): 1.65,
    ("A", "C"): 1.75, ("U", "T"): 2.05, ("T", "T"): 2.05, ("A", "A"): 2.40, ("T", "C"): 2.45,
    ("C", "A"): 2.85, ("C", "T"): 3.05, ("C", "C"): 3.25,
}
DEV_RIGHT_SLOPE = {"target": -0.381073, "donor": -0.137566}


def rc(s: str) -> str:
    return s.upper().translate(COMP_MAP)[::-1]


def dg37(dh: float, ds: float) -> float:
    return dh - (T_37C / 1000.0) * ds


def calc_dnadna_dg(seq: str) -> float:
    dh, ds = 0.2, -5.7
    for end in (seq[0], seq[-1]):
        if end in ("A", "T"):
            dh += 2.2
            ds += 6.9
    for i in range(len(seq) - 1):
        h, s = DNA_NN4[f"{seq[i:i+2]}/{COMP[seq[i]]}{COMP[seq[i+1]]}"]
        dh, ds = dh + h, ds + s
    return dg37(dh, ds)


def calc_rnadna_dg(seq: str) -> float:
    dh, ds = 1.9, -3.9
    for i in range(len(seq) - 1):
        h, s = R_DNA_NN1[f"{seq[i:i+2]}/{COMP[seq[i]]}{COMP[seq[i+1]]}"]
        dh, ds = dh + h, ds + s
    return dg37(dh, ds)


def calc_ddg_p12_14(prog14: str, site14: str) -> float:
    """Zero-parameter Sugimoto/Watkins - SantaLucia excess ddG over positions p11->p14."""
    def mm_dg(rna_s: str, dna_s: str) -> float:
        L = len(rna_s)
        dg = calc_rnadna_dg(rna_s)
        mm_p = [i for i in range(L) if dna_s[i] != COMP[rna_s[i]]]
        for i in mm_p:
            rb, db = rna_s[i], dna_s[i]
            if 0 < i < L - 1 and (i - 1) not in mm_p and (i + 1) not in mm_p and (rb, rb, db) in WATKINS_5P and (rb, rna_s[i + 1], db) in WATKINS_3P:
                wc_l = dg37(*R_DNA_NN1[f"{rna_s[i-1:i+1]}/{COMP[rna_s[i-1]]}{COMP[rna_s[i]]}"])
                wc_r = dg37(*R_DNA_NN1[f"{rna_s[i:i+2]}/{COMP[rna_s[i]]}{COMP[rna_s[i+1]]}"])
                dg += (WATKINS_5P[(rna_s[i - 1], rb, db)] + WATKINS_3P[(rb, rna_s[i + 1], db)]) - (wc_l + wc_r)
            else:
                dg += SUGIMOTO2000_MM[(rb, db)]
        return dg

    dg_r = mm_dg(rc(prog14[7:14]), site14[7:14][::-1]) - mm_dg(rc(prog14[7:11]), site14[7:11][::-1])
    dg_d = sum(dg37(*DNA_NN4[f"{site14[k:k+2]}/{COMP[site14[k]]}{COMP[site14[k+1]]}"]) for k in (10, 11, 12))
    return float(dg_r - dg_d)


def make_canonical_brna177(tbl11: str, dbl11: str = WT_DONOR) -> str:
    return (
        "AGTGCAGAGAAAATCGGCCAGTTTTCTCTGCCTGCAGTCCGCATGCCGT"
        + tbl11[:9] + "TGGGTTCTAACCTGTTGC" + rc(tbl11[7:11]) + "AT"
        + "TTATGCAGCGGACTGCCTTTCTCCCAAAGTGATAAACCGG"
        + dbl11[:8] + "ATGGACCGGTTTTCCCGGTAATCCGTATTTG" + rc(dbl11[7:11]) + "GTTGGTTTCACT"
    )


def _fold_brna_task(args: tuple[str, str]) -> tuple[str, list[float]]:
    RNA.params_load_RNA_Turner2004()
    seq, screen = args
    n = len(seq)
    if screen == "target":
        l0, r0, p0 = list(range(49, 58)), list(range(73, 82)), [49, 50, 51, 52, 53, 54, 55, 76, 77]
        c0, h0, s0 = [56, 57, 78, 79], [80, 81], list(range(33, 49)) + list(range(58, 73)) + list(range(82, 98))
        o0 = list(range(122, 130)) + list(range(156, 167))
    else:
        l0, r0, p0 = list(range(122, 130)), list(range(156, 167)), [122, 123, 124, 125, 126, 127, 128, 161, 162]
        c0, h0, s0 = [129, 163, 164], [165, 166], list(range(108, 122)) + list(range(130, 156)) + list(range(167, 177))
        o0 = list(range(49, 58)) + list(range(73, 82))
    b0 = l0 + r0
    bs1, ss1, os1 = {p + 1 for p in b0}, {p + 1 for p in s0}, {p + 1 for p in o0}
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, efe = fc.pf()
    ed, bpp = fc.mean_bp_distance(), fc.bpp()

    def c_efe(pl: list[int]) -> float:
        fcc = RNA.fold_compound(seq)
        for p in pl:
            fcc.hc_add_up(p + 1, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
        _, mc = fcc.mfe()
        fcc.exp_params_rescale(mc)
        return float(fcc.pf()[1])

    eo_b, eo_l, eo_r, eo_h = c_efe(b0), c_efe(l0), c_efe(r0), c_efe(h0)
    pp = [0.0] * (n + 1)
    for i1 in range(1, n + 1):
        pp[i1] = sum(bpp[i1][j1] for j1 in range(i1 + 1, n + 1) if bpp[i1][j1] > 0.0) + sum(
            bpp[j1][i1] for j1 in range(1, i1) if bpp[j1][i1] > 0.0
        )
    pu = [max(0.0, 1.0 - pp[i]) for i in range(n + 1)]
    p_int = p_scaf = p_oth = 0.0
    for i1 in bs1:
        for j1 in range(1, n + 1):
            if j1 == i1:
                continue
            pij = bpp[i1][j1] if i1 < j1 else bpp[j1][i1]
            if pij > 0.0:
                if j1 in bs1: p_int += pij
                elif j1 in ss1: p_scaf += pij
                elif j1 in os1: p_oth += pij
    nb = float(len(b0))
    return seq, [
        mfe, efe, mfe - efe, ed, eo_b - efe, eo_l - efe, eo_r - efe, eo_h - efe,
        sum(pu[p + 1] for p in b0) / nb, min(pu[p + 1] for p in b0),
        sum(pu[p + 1] for p in l0) / float(len(l0)), sum(pu[p + 1] for p in r0) / float(len(r0)),
        sum(pu[p + 1] for p in c0) / float(len(c0)), sum(pu[p + 1] for p in h0) / float(len(h0)),
        p_int / nb, p_scaf / nb, p_oth / nb, sum(pp[p + 1] for p in s0) / float(len(s0)),
    ] + [pu[p + 1] for p in p0]


def _fold_dna31_task(seq: str) -> tuple[str, list[float]]:
    RNA.params_load_DNA_Mathews2004()
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    return seq, [float(mfe), float(fc.pf()[1])]


def _build_layout() -> tuple[list[str], dict[str, list[int]]]:
    names: list[str] = []
    blocks: dict[str, list[int]] = {}
    def add(b: str, c: list[str]) -> None:
        s = len(names); names.extend(c); blocks[b] = list(range(s, len(names)))
    add("B_54", [f"b54_g{g}_{t}" for g in range(9) for t in ("is_mm", "is_wobble", "is_purine", "dna_A", "dna_C", "dna_G")])
    add("F_CTRL", ["ctrl_gc_all9", "ctrl_gc_left7", "ctrl_gc_right2", "ctrl_max_homopol", "ctrl_polyA4", "ctrl_polyC4", "ctrl_polyG4", "ctrl_polyT4", "ctrl_hamm_wt_dna", "ctrl_hamm_wt_loop", "ctrl_prom_m10", "ctrl_prom_m35"])
    add("F_FOLD", ["fold_mfe", "fold_efe", "fold_mfe_minus_efe", "fold_ens_div", "fold_dg_open_both", "fold_dg_open_left", "fold_dg_open_right", "fold_dg_open_hsg", "fold_punp_mean", "fold_punp_min", "fold_punp_left", "fold_punp_right", "fold_punp_core", "fold_punp_hsg", "fold_p_pair_int", "fold_p_pair_scaf", "fold_p_pair_other_loop", "fold_scaf_stem_prob"] + [f"fold_punp_pos{g}" for g in range(9)] + ["fold_dna31_mfe", "fold_dna31_efe"])
    add("F_RLOOP", ["rloop_dg_rnadna_left", "rloop_dg_rnadna_right", "rloop_dg_rnadna_tot", "rloop_dg_dnadna_left", "rloop_dg_dnadna_right", "rloop_dg_dnadna_tot", "rloop_ddg_left", "rloop_ddg_right", "rloop_ddg_tot", "rloop_dg_rnadna_arm_diff"] + [f"rloop_dinuc_{di}" for di in DINUCS_16] + [f"rloop_step{s}_{di}" for s in range(7) for di in DINUCS_16])
    add("F_HSG", ["hsg_p6_match_partner", "hsg_p7_match_partner", "hsg_p6p7_both_match", "hsg_wc_bonds_vs_partner", "hsg_p6_purine", "hsg_p7_purine"] + [f"hsg_p6p7_{di}" for di in DINUCS_16[:-1]])
    add("F_MM16", [f"mm16_global_{p}" for p in MM_PAIRS_12] + [f"mm16_g{g}_{p}" for g in range(9) for p in MM_PAIRS_12] + ["mm16_flank_5p_gc", "mm16_flank_3p_gc", "mm16_flank_both_gc", "mm16_flank_both_at", "mm16_local3bp_dnadna_dg", "mm16_core_adjacent", "mm16_arm_distal_end", "mm16_wobble_exact_rGdT", "mm16_wobble_exact_rUdG"])
    return names, blocks


FEATURE_NAMES, BLOCKS = _build_layout()


def compute_features(records: list[tuple[str, str, str, str]], screen: str, workers: int = 1) -> np.ndarray:
    ub = sorted({r[2] for r in records}); ud = sorted({r[3] for r in records})
    if workers > 1 and (len(ub) >= 8 or len(ud) >= 16):
        with ProcessPoolExecutor(max_workers=workers) as ex:
            bc = dict(ex.map(_fold_brna_task, [(b, screen) for b in ub], chunksize=16))
            dc = dict(ex.map(_fold_dna31_task, ud, chunksize=64))
    else:
        bc = {b: _fold_brna_task((b, screen))[1] for b in ub}
        dc = {d: _fold_dna31_task(d)[1] for d in ud}
    din_i = {di: i for i, di in enumerate(DINUCS_16)}
    p67_i = {di: i for i, di in enumerate(DINUCS_16[:-1])}
    wt = WT_TARGET if screen == "target" else WT_DONOR
    pp67 = WT_DONOR[5:7] if screen == "target" else WT_TARGET[5:7]
    X = np.zeros((len(records), len(FEATURE_NAMES)), dtype=np.float64)
    ob, oc, of_, or_, oh, om = BLOCKS["B_54"][0], BLOCKS["F_CTRL"][0], BLOCKS["F_FOLD"][0], BLOCKS["F_RLOOP"][0], BLOCKS["F_HSG"][0], BLOCKS["F_MM16"][0]
    mfo = om + 12 + 9 * 12
    for i, (dna, loop, b177, d31) in enumerate(records):
        row = X[i]
        for g, pos in enumerate(PROG_POS):
            db, lb = dna[pos], loop[pos]; o = ob + g * 6
            row[o + 0] = float(db != lb)
            row[o + 1] = float((db == "G" and lb == "A") or (db == "T" and lb == "C"))
            row[o + 2] = float((db in ("A", "G")) and (lb in ("T", "C")))
            if db == "A": row[o + 3] = 1.0
            elif db == "C": row[o + 4] = 1.0
            elif db == "G": row[o + 5] = 1.0
        cur = best = 1; bb = {b: 0 for b in DNA_BASES}; bb[loop[0]] = 1
        for k in range(1, len(loop)):
            cur = cur + 1 if loop[k] == loop[k - 1] else 1
            best = max(best, cur); bb[loop[k]] = max(bb[loop[k]], cur)
        pm10 = max(sum(d31[k + j] == "TATAAT"[j] for j in range(6)) for k in range(len(d31) - 5)) / 6.0
        pm35 = max(sum(d31[k + j] == "TTGACA"[j] for j in range(6)) for k in range(len(d31) - 5)) / 6.0
        for ic, v in enumerate([
            sum(loop[p] in ("G", "C") for p in PROG_POS) / 9.0, sum(b in ("G", "C") for b in loop[:7]) / 7.0,
            sum(b in ("G", "C") for b in loop[9:11]) / 2.0, best / 11.0, float(bb["A"] >= 4), float(bb["C"] >= 4),
            float(bb["G"] >= 4), float(bb["T"] >= 4), sum(dna[p] != wt[p] for p in PROG_POS) / 9.0,
            sum(loop[p] != wt[p] for p in PROG_POS) / 9.0, pm10, pm35,
        ]):
            row[oc + ic] = v
        fv = bc[b177] + dc[d31]
        row[of_ : of_ + len(fv)] = fv
        lr, rr = loop[:9], rc(loop[7:11])
        dgrl, dgrr, dgdl, dgdr = calc_rnadna_dg(lr), calc_rnadna_dg(rr), calc_dnadna_dg(dna[:9]), calc_dnadna_dg(dna[7:11])
        for ir, v in enumerate([dgrl, dgrr, dgrl + dgrr, dgdl, dgdr, dgdl + dgdr, dgrl - dgdl, dgrr - dgdr, (dgrl - dgdl) + (dgrr - dgdr), dgrl - dgrr]):
            row[or_ + ir] = v
        for si, di in enumerate([lr[k : k + 2] for k in range(6)] + [rc(loop[9:11])]):
            di_i = din_i[di]; row[or_ + 10 + di_i] += 1.0 / 7.0; row[or_ + 26 + si * 16 + di_i] = 1.0
        p6, p7 = loop[5], loop[6]; m6, m7 = float(p6 == pp67[0]), float(p7 == pp67[1])
        wcb = ((3 if m6 and p6 in ("G", "C") else 2 * m6) + (3 if m7 and p7 in ("G", "C") else 2 * m7)) / 6.0
        row[oh : oh + 6] = [m6, m7, float(m6 > 0 and m7 > 0), wcb, float(p6 in ("A", "G")), float(p7 in ("A", "G"))]
        if p6 + p7 in p67_i: row[oh + 6 + p67_i[p6 + p7]] = 1.0
        for g, pos in enumerate(PROG_POS):
            db, lb = dna[pos], loop[pos]
            if db == lb: continue
            rb, d_b = (lb, COMP[db]) if pos <= 6 else (COMP[lb], db)
            pc = f"r{rb}:d{d_b}"; pi = MM_PAIR_TO_IDX[pc]
            row[om + pi] += 1.0; row[om + 12 + g * 12 + pi] = 1.0
            j31 = 10 + pos; gc5, gc3 = float(d31[j31 - 1] in ("G", "C")), float(d31[j31 + 1] in ("G", "C"))
            row[mfo + 0] += gc5; row[mfo + 1] += gc3; row[mfo + 2] += float(gc5 > 0 and gc3 > 0); row[mfo + 3] += float(gc5 == 0 and gc3 == 0)
            row[mfo + 4] += calc_dnadna_dg(d31[j31 - 1 : j31 + 2]); row[mfo + 5] += float(pos in (6, 9)); row[mfo + 6] += float(pos in (0, 10))
            row[mfo + 7] += float(pc == "rG:dT"); row[mfo + 8] += float(pc == "rT:dG")
    dgo, dgr = X[:, FEATURE_NAMES.index("fold_dg_open_both")], X[:, FEATURE_NAMES.index("rloop_dg_rnadna_tot")]
    return np.column_stack([X, np.maximum(0.0, dgo - 5.0), np.maximum(0.0, dgo - 8.0), dgo * dgr, dgo * dgo, dgr * dgr])


def _eval_spline(e: float, knots: list[float], g_raw: list[float]) -> float:
    m = 4 + len(knots)
    def bd(val: float):
        b = [1.0, val, val * val, val ** 3] + [0.0] * len(knots)
        d = [0.0, 1.0, 2.0 * val, 3.0 * val * val] + [0.0] * len(knots)
        for k, kn in enumerate(knots):
            if val > kn:
                df = val - kn; b[4 + k] = df ** 3; d[4 + k] = 3.0 * df * df
        return b, d
    lo, hi = knots[0] - 0.15, knots[-1] + 0.15
    if e < lo:
        b, d = bd(lo); b = [b[j] + d[j] * (e - lo) for j in range(m)]
    elif e > hi:
        b, d = bd(hi); b = [b[j] + d[j] * (e - hi) for j in range(m)]
    else:
        b, _ = bd(e)
    return sum(b[j] * g_raw[j] for j in range(m))


class HeroScorer:
    def __init__(self, model_dict: dict[str, Any]):
        self.screen = model_dict["screen"]
        self.col_indices = np.asarray(model_dict["col_indices"], dtype=np.int64)
        self.feature_names = list(model_dict["feature_names"])
        sm = model_dict["sim_model"]
        self.col_mean = np.asarray(sm["col_mean"], dtype=np.float64)
        self.col_std = np.asarray(sm["col_std"], dtype=np.float64)
        self.b = np.asarray(sm["b"], dtype=np.float64)
        self.eta_mean, self.eta_std = float(sm["eta_mean"]), float(sm["eta_std"])
        self.y_mean, self.y_std = float(sm["y_mean"]), float(sm["y_std"])
        self.knots, self.g_raw = list(sm["link"]["knots"]), list(sm["link"]["g_raw"])

    def predict_batch(self, X_aug: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        Xs = (X_aug[:, self.col_indices] - self.col_mean) / self.col_std
        eta_n = ((Xs @ self.b) - self.eta_mean) / self.eta_std
        mu = np.array([self.y_mean + self.y_std * _eval_spline(float(e), self.knots, self.g_raw) for e in eta_n])
        return mu, eta_n


def load_frozen_models(path: str | pathlib.Path | None = None) -> dict[str, HeroScorer]:
    p = pathlib.Path(path) if path else pathlib.Path(__file__).resolve().parent / "weights" / "v03_go_frozen_models.json"
    d = json.loads(p.read_text())
    return {k: HeroScorer(d[k]) for k in ("target_hero", "donor_hero", "target_m0", "donor_m0")}


def score_guide(dna11: str, loop11: str, dna31: str | None = None, mode: str = "target", partner_loop11: str | None = None) -> dict[str, Any]:
    dna11, loop11 = dna11.upper(), loop11.upper()
    d31 = dna31.upper() if dna31 else ("GTACGATCGG" + dna11 + "CCGATCGATG")
    partner = (partner_loop11 or (WT_DONOR if mode == "target" else WT_TARGET)).upper()
    b177 = make_canonical_brna177(loop11, partner) if mode == "target" else make_canonical_brna177(partner, loop11)
    scorer = load_frozen_models()[f"{mode}_hero"]
    Xa = compute_features([(dna11, loop11, b177, d31)], mode, workers=1)
    mu, eta = scorer.predict_batch(Xa)
    warns = []
    if Xa[0, FEATURE_NAMES.index("fold_dg_open_both")] > 8.0: warns.append("HIGH_FOLD_OCCLUSION")
    if "TTTT" in loop11 or "AAAA" in loop11: warns.append("HOMOPOLYMER_4_POLYU_RISK")
    if loop11[7:9] != "CT": warns.append("NON_CT_CORE")
    return {"mode": mode, "pred_log10_cpm_plus1": float(mu[0]), "latent_eta": float(eta[0]), "fold_dg_open_both": float(Xa[0, FEATURE_NAMES.index("fold_dg_open_both")]), "warnings": warns}
