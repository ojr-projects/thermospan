#!/usr/bin/env python3
"""BridgeRNADesigner v2: Mechanistically Interpretable Biophysical Activity & Risk Scorer.

Uses the frozen 299-col Hierarchical Block-L2 BiophysSIM_v02 SIM parameters from:
  workspaces/11_bridge_rna_biophysics/results/v02_hero_weights.json

Computes per (dna11, loop11, dna31) in Target or Donor mode:
  - Predicted log10(CPM+1) activity & percentile vs DEV mm=0 baseline
  - Latent biophysical linear index (eta_n)
  - Exact mechanism-level linear additive decomposition (in std units of eta):
      * RNA_folding_occlusion (F_FOLD: dG_open, bpp, MFE, ensemble diversity, DNA MFE)
      * Rloop_thermo_and_dinuc (Sugimoto/SantaLucia dG37 + B_54 DNA bases + 105 rloop_step dinucleotide steps)
      * Mismatch_identity_and_flanks (strand-exact r:d chemistry x position + 3bp flanking context)
      * Folding_x_Rloop_nonlinearity (dG_open hinges, dG_open x dG_rnadna, quadratics)
  - Mechanistic warning flags (HIGH_FOLD_OCCLUSION, WEAK_RLOOP, STABLE_TARGET_DUPLEX, etc.)
  - Optional genome-wide CT-core off-target risk scan with principled 2-channel score:
      Risk_2Ch(gamma=0.05) = log10(10^mu_TBL + 0.05 * 10^mu_DBL)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
from typing import Any

import numpy as np

WS = pathlib.Path("/home/oliver/code/Multicollis-maximalis/workspaces/11_bridge_rna_biophysics")
sys.path.insert(0, str(WS / "scripts"))
import extract_biophysics_dev as ebd  # noqa: E402

COMP_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES3 = ("A", "C", "G")
BASES4 = ("A", "C", "G", "T")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

WT_TARGET = "GGGACCCCTAG"
WT_DONOR = "ACAGTATCTTG"


def rc(s: str) -> str:
    return s.translate(COMP_MAP)[::-1]


def make_canonical_brna177(tbl11: str, dbl11: str = WT_DONOR) -> str:
    tmpl = (
        "AGTGCAGAGAAAATCGGCCAGTTTTCTCTGCCTGCAGTCCGCATGCCGT"
        + tbl11[:9]
        + "TGGGTTCTAACCTGT"
        + "TGC" + rc(tbl11[7:11]) + "AT"
        + "TTATGCAGCGGACTGCCTTTCTCCCAAAGTGATAAACCGG"
        + dbl11[:8]
        + "ATGGACCGGTTTTCCCGGTAATCCGTATTTG"
        + rc(dbl11[7:11])
        + "GTTGGTTTCACT"
    )
    if len(tmpl) != 177:
        raise ValueError(f"Expected 177-nt bRNA, got {len(tmpl)}")
    return tmpl


def eval_spline_scalar(e: float, knots: list[float], g_raw: list[float]) -> float:
    m = 4 + len(knots)

    def basis_deriv(val: float):
        b = [1.0, val, val * val, val * val * val] + [0.0] * len(knots)
        d = [0.0, 1.0, 2.0 * val, 3.0 * val * val] + [0.0] * len(knots)
        for k, kn in enumerate(knots):
            diff = val - kn
            if diff > 0.0:
                b[4 + k] = diff * diff * diff
                d[4 + k] = 3.0 * diff * diff
        return b, d

    if len(knots) >= 2:
        lo, hi = knots[0] - 0.15, knots[-1] + 0.15
        if e < lo:
            b, d = basis_deriv(lo)
            delta = e - lo
            b = [b[j] + d[j] * delta for j in range(m)]
        elif e > hi:
            b, d = basis_deriv(hi)
            delta = e - hi
            b = [b[j] + d[j] * delta for j in range(m)]
        else:
            b, _ = basis_deriv(e)
    else:
        b, _ = basis_deriv(e)
    return sum(b[j] * g_raw[j] for j in range(m))


def augment_v02_matrix(X_base: np.ndarray, feat_names: list[str]) -> tuple[np.ndarray, list[str]]:
    """Appends the exact 5 nonlinear folding/R-loop columns matching Go augmentInteractions (383 -> 388 cols)."""
    nidx = {nm: i for i, nm in enumerate(feat_names)}
    dg_o = X_base[:, nidx["fold_dg_open_both"]]
    dg_r = X_base[:, nidx["rloop_dg_rnadna_tot"]]
    extra_cols = [
        np.maximum(0.0, dg_o - 5.0),
        np.maximum(0.0, dg_o - 8.0),
        dg_o * dg_r,
        dg_o * dg_o,
        dg_r * dg_r,
    ]
    extra_names = [
        "hinge_dg_open_5", "hinge_dg_open_8", "inter_dg_open_x_rnadna", "quad_dg_open_sq", "quad_rnadna_sq"
    ]
    return np.column_stack([X_base] + extra_cols), feat_names + extra_names


def mech_group(name: str) -> str:
    if name.startswith("fold_"):
        return "RNA_folding_and_DNA_duplex"
    if name.startswith("rloop_") or name.startswith("loop_mono_") or (name.startswith("b54_") and "_dna_" in name):
        return "Rloop_thermo_and_dinuc"
    if name.startswith("mm16_") or (name.startswith("b54_") and "_dna_" not in name):
        return "Mismatch_identity_and_flanks"
    if name.startswith(("hinge_", "inter_", "quad_")):
        return "Folding_x_Rloop_nonlinearity"
    return "Other"


class HeroV02Scorer:
    def __init__(self, hero_json: dict):
        self.screen = hero_json["screen"]
        self.col_indices = np.asarray(hero_json["col_indices"], dtype=np.int64)
        self.feature_names = list(hero_json["feature_names"])
        sm = hero_json["sim_model"]
        self.col_mean = np.asarray(sm["col_mean"], dtype=np.float64)
        self.col_std = np.asarray(sm["col_std"], dtype=np.float64)
        self.b = np.asarray(sm["b"], dtype=np.float64)
        self.eta_mean = float(sm["eta_mean"])
        self.eta_std = float(sm["eta_std"])
        self.y_mean = float(sm["y_mean"])
        self.y_std = float(sm["y_std"])
        self.knots = list(sm["link"]["knots"])
        self.g_raw = list(sm["link"]["g_raw"])
        self.groups = [mech_group(nm) for nm in self.feature_names]

    def predict_batch(self, X_aug: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        Xsub = X_aug[:, self.col_indices]
        Xs = (Xsub - self.col_mean) / self.col_std
        eta_raw = Xs @ self.b
        eta_n = (eta_raw - self.eta_mean) / self.eta_std
        mu_w = np.array([eval_spline_scalar(float(e), self.knots, self.g_raw) for e in eta_n], dtype=np.float64)
        mu = self.y_mean + self.y_std * mu_w
        return mu, eta_n

    def explain_one(self, x_aug_row: np.ndarray, X_base_row: np.ndarray, base_feat_names: list[str]) -> dict[str, Any]:
        Xsub = x_aug_row[self.col_indices]
        Xs = (Xsub - self.col_mean) / self.col_std
        contribs = (Xs * self.b) / self.eta_std
        eta_n = float((np.dot(Xs, self.b) - self.eta_mean) / self.eta_std)
        mu = float(self.y_mean + self.y_std * eval_spline_scalar(eta_n, self.knots, self.g_raw))

        by_mech: dict[str, float] = {}
        for grp, c in zip(self.groups, contribs):
            by_mech[grp] = by_mech.get(grp, 0.0) + float(c)

        bidx = {nm: i for i, nm in enumerate(base_feat_names)}
        dg_open = float(X_base_row[bidx["fold_dg_open_both"]])
        punp_mean = float(X_base_row[bidx["fold_punp_mean"]])
        dg_rnadna = float(X_base_row[bidx["rloop_dg_rnadna_tot"]])
        dg_dnadna = float(X_base_row[bidx["rloop_dg_dnadna_tot"]])

        flags = []
        if dg_open > 6.5 or punp_mean < 0.35:
            flags.append(f"HIGH_FOLD_OCCLUSION(dG_open={dg_open:.2f} kcal/mol, punp={punp_mean:.2f})")
        if dg_rnadna > -12.0:
            flags.append(f"WEAK_RNA_DNA_RLOOP(dG={dg_rnadna:.2f} kcal/mol)")
        if (dg_rnadna - dg_dnadna) > 3.5:
            flags.append(f"STABLE_COMPETING_DNA_DUPLEX(ddG={dg_rnadna - dg_dnadna:+.2f} kcal/mol)")

        return {
            "screen": self.screen,
            "pred_log10_cpm1": mu,
            "eta_z": eta_n,
            "biophysical_readouts": {
                "fold_dg_open_both_kcal": dg_open,
                "fold_punp_mean": punp_mean,
                "rloop_dg_rnadna_kcal": dg_rnadna,
                "rloop_dg_dnadna_kcal": dg_dnadna,
                "rloop_net_ddg_kcal": dg_rnadna - dg_dnadna,
            },
            "mechanism_contributions_eta_z": by_mech,
            "warning_flags": flags,
        }


def compute_base_matrix(records: list[tuple[str, str, str, str]], screen: str, feat_names: list[str], blocks: dict[str, list[int]]) -> np.ndarray:
    """Computes the exact 383-col feature matrix for (dna11, loop11, brna177, dna31) records."""
    # Single-process or fast pool for folding
    brna_cache = {b: ebd._fold_brna_task((b, screen))[1] for b in {r[2] for r in records}}
    dna_cache = {d: ebd._fold_dna31_task(d)[1] for d in {r[3] for r in records}}
    dinuc_idx = {di: idx for idx, di in enumerate(ebd.DINUCS_16)}
    p6p7_idx = {di: idx for idx, di in enumerate(ebd.DINUCS_16[:-1])}
    is_target = screen == "target"
    wt_dna = ebd.WT_TARGET if is_target else ebd.WT_DONOR
    partner_p6p7 = ebd.WT_DONOR[5:7] if is_target else ebd.WT_TARGET[5:7]

    n = len(records)
    nf = len(feat_names)
    X = np.zeros((n, nf), dtype=np.float64)
    off_b54 = blocks["B_54"][0]
    off_c = blocks["F_CTRL"][0]
    off_f = blocks["F_FOLD"][0]
    off_r = blocks["F_RLOOP"][0]
    off_h = blocks["F_HSG"][0]
    off_m = blocks["F_MM16"][0]
    mm_flank_offset = off_m + 12 + 9 * 12

    for i, (dna, loop, brna_177, dna31) in enumerate(records):
        row = X[i]
        for g, pos in enumerate(ebd.PROG_POS):
            db, lb = dna[pos], loop[pos]
            o = off_b54 + g * 6
            if db != lb:
                row[o + 0] = 1.0
            if (db == "G" and lb == "A") or (db == "T" and lb == "C"):
                row[o + 1] = 1.0
            if (db in ("A", "G")) and (lb in ("T", "C")):
                row[o + 2] = 1.0
            if db == "A":
                row[o + 3] = 1.0
            elif db == "C":
                row[o + 4] = 1.0
            elif db == "G":
                row[o + 5] = 1.0

        loop9 = "".join(loop[pos] for pos in ebd.PROG_POS)
        mh, pA4, pC4, pG4, pT4 = ebd.max_homopolymer(loop)
        pm10, pm35 = ebd.promoter_score(dna31)
        for idx_c, v in enumerate([
            sum(b in ("G", "C") for b in loop9) / 9.0,
            sum(b in ("G", "C") for b in loop[:7]) / 7.0,
            sum(b in ("G", "C") for b in loop[9:11]) / 2.0,
            float(mh) / 11.0, float(pA4), float(pC4), float(pG4), float(pT4),
            sum(dna[k] != wt_dna[k] for k in ebd.PROG_POS) / 9.0,
            sum(loop[k] != wt_dna[k] for k in ebd.PROG_POS) / 9.0,
            pm10, pm35,
        ]):
            row[off_c + idx_c] = v

        for idx_f, v in enumerate(brna_cache[brna_177] + dna_cache[dna31]):
            row[off_f + idx_f] = v

        left_rna = loop[:9]
        right_rna = ebd.revcomp(loop[7:11])
        dg_rna_l = ebd.calc_rnadna_dg(left_rna)
        dg_rna_r = ebd.calc_rnadna_dg(right_rna)
        dg_dna_l = ebd.calc_dnadna_dg(dna[:9])
        dg_dna_r = ebd.calc_dnadna_dg(dna[7:11])
        ddg_l = dg_rna_l - dg_dna_l
        ddg_r = dg_rna_r - dg_dna_r
        for idx_r, v in enumerate([
            dg_rna_l, dg_rna_r, dg_rna_l + dg_rna_r,
            dg_dna_l, dg_dna_r, dg_dna_l + dg_dna_r,
            ddg_l, ddg_r, ddg_l + ddg_r, dg_rna_l - dg_rna_r,
        ]):
            row[off_r + idx_r] = v

        steps_rna = [left_rna[k:k+2] for k in range(6)] + [ebd.revcomp(loop[9:11])]
        for step_idx, di in enumerate(steps_rna):
            d_i = dinuc_idx[di]
            row[off_r + 10 + d_i] += 1.0 / 7.0
            row[off_r + 10 + 16 + step_idx * 16 + d_i] = 1.0

        p6, p7 = loop[5], loop[6]
        m6, m7 = float(p6 == partner_p6p7[0]), float(p7 == partner_p6p7[1])
        m67 = float(m6 > 0 and m7 > 0)
        wc_bonds = float(
            (3 if (p6 == partner_p6p7[0] and p6 in ("G", "C")) else (2 if p6 == partner_p6p7[0] else 0)) +
            (3 if (p7 == partner_p6p7[1] and p7 in ("G", "C")) else (2 if p7 == partner_p6p7[1] else 0))
        ) / 6.0
        for idx_h, v in enumerate([m6, m7, m67, wc_bonds, float(p6 in ("A", "G")), float(p7 in ("A", "G"))]):
            row[off_h + idx_h] = v
        if (p6 + p7) in p6p7_idx:
            row[off_h + 6 + p6p7_idx[p6 + p7]] = 1.0

        for g, pos in enumerate(ebd.PROG_POS):
            db, lb = dna[pos], loop[pos]
            if db == lb:
                continue
            if pos <= 6:
                r_base, d_base = lb, ebd.COMP[db]
            else:
                r_base, d_base = ebd.COMP[lb], db
            pair_code = f"r{r_base}:d{d_base}"
            p_i = ebd.MM_PAIR_TO_IDX[pair_code]
            row[off_m + p_i] += 1.0
            row[off_m + 12 + g * 12 + p_i] = 1.0
            j31 = 10 + pos
            f5, f3 = dna31[j31 - 1], dna31[j31 + 1]
            gc5, gc3 = float(f5 in ("G", "C")), float(f3 in ("G", "C"))
            row[mm_flank_offset + 0] += gc5
            row[mm_flank_offset + 1] += gc3
            row[mm_flank_offset + 2] += float(gc5 > 0 and gc3 > 0)
            row[mm_flank_offset + 3] += float(gc5 == 0 and gc3 == 0)
            row[mm_flank_offset + 4] += ebd.calc_dnadna_dg(dna31[j31 - 1 : j31 + 2])
            if pos in (6, 9):
                row[mm_flank_offset + 5] += 1.0
            if pos in (0, 10):
                row[mm_flank_offset + 6] += 1.0
            if pair_code == "rG:dT":
                row[mm_flank_offset + 7] += 1.0
            if pair_code == "rT:dG":
                row[mm_flank_offset + 8] += 1.0
    return X


def main() -> None:
    ap = argparse.ArgumentParser(description="BridgeRNADesigner v2 biophysical activity & off-target risk CLI")
    ap.add_argument("--target", type=str, default=WT_TARGET, help="11-nt Target / TBL DNA sequence (CT core at pos 7:9)")
    ap.add_argument("--donor", type=str, default=WT_DONOR, help="11-nt Donor / DBL DNA sequence (CT core at pos 7:9)")
    ap.add_argument("--dna", type=str, default="", help="Optional mismatched genomic 11-nt DNA sequence")
    ap.add_argument("--loop", type=str, default="", help="Optional 11-nt bridge RNA loop sequence (defaults to matched)")
    ap.add_argument("--mode", choices=["target", "donor", "pair"], default="pair", help="Score single arm or both arms")
    ap.add_argument("--genome-fasta", type=str, default="", help="Optional genome FASTA for top-K off-target risk scan")
    ap.add_argument("--top-k", type=int, default=10, help="Top-K off-target risk sites when scanning genome")
    args = ap.parse_args()

    proc_dir = pathlib.Path("/home/oliver/code/Multicollis-maximalis/scratch/11_bridge_rna_biophysics/processed")
    man = json.loads((proc_dir / "feature_blocks.json").read_text())
    feat_names = man["feature_names"]
    blocks = man["blocks"]
    bundle = json.loads((WS / "results" / "v02_hero_weights.json").read_text())
    t_scorer = HeroV02Scorer(bundle["target_hero"])
    d_scorer = HeroV02Scorer(bundle["donor_hero"])

    tbl11 = args.target.strip().upper()
    dbl11 = args.donor.strip().upper()
    brna177 = make_canonical_brna177(tbl11, dbl11)

    report: dict[str, Any] = {"tbl11": tbl11, "dbl11": dbl11}
    if args.mode in ("target", "pair"):
        dna_t = args.dna.strip().upper() if (args.dna and args.mode == "target") else tbl11
        loop_t = args.loop.strip().upper() if (args.loop and args.mode == "target") else tbl11
        dna31_t = "TAATACCACC" + dna_t + "AGATGAGCTC"
        Xb = compute_base_matrix([(dna_t, loop_t, brna177, dna31_t)], "target", feat_names, blocks)
        Xa, _ = augment_v02_matrix(Xb, feat_names)
        report["target_score"] = t_scorer.explain_one(Xa[0], Xb[0], feat_names)

    if args.mode in ("donor", "pair"):
        dna_d = args.dna.strip().upper() if (args.dna and args.mode == "donor") else dbl11
        loop_d = args.loop.strip().upper() if (args.loop and args.mode == "donor") else dbl11
        dna31_d = "GCAGGCCATA" + dna_d + "TATTATCCCT"
        Xb = compute_base_matrix([(dna_d, loop_d, brna177, dna31_d)], "donor", feat_names, blocks)
        Xa, _ = augment_v02_matrix(Xb, feat_names)
        report["donor_score"] = d_scorer.explain_one(Xa[0], Xb[0], feat_names)

    if args.genome_fasta:
        gpath = pathlib.Path(args.genome_fasta)
        gseq = "".join(l.strip() for l in gpath.read_text().splitlines() if not l.startswith(">")).upper()
        gn = len(gseq)
        t_recs, d_recs, meta = [], [], []
        for idx in _iter_core_hits(gseq, "CT"):
            if idx >= 20 and idx + 20 <= gn:
                s11, s31 = gseq[idx - 7 : idx + 4], gseq[idx - 17 : idx + 14]
                if "N" not in s31 and (sum(s11[k] != tbl11[k] for k in range(11)) <= 3 or sum(s11[k] != dbl11[k] for k in range(11)) <= 3):
                    t_recs.append((s11, tbl11, brna177, s31))
                    d_recs.append((s11, dbl11, brna177, s31))
                    meta.append((s11, "+", idx))
        for idx in _iter_core_hits(gseq, "AG"):
            if idx >= 20 and idx + 20 <= gn:
                s11, s31 = rc(gseq[idx - 2 : idx + 9]), rc(gseq[idx - 12 : idx + 19])
                if "N" not in s31 and (sum(s11[k] != tbl11[k] for k in range(11)) <= 3 or sum(s11[k] != dbl11[k] for k in range(11)) <= 3):
                    t_recs.append((s11, tbl11, brna177, s31))
                    d_recs.append((s11, dbl11, brna177, s31))
                    meta.append((s11, "-", idx))
        if t_recs:
            Xt_b = compute_base_matrix(t_recs, "target", feat_names, blocks)
            Xt_a, _ = augment_v02_matrix(Xt_b, feat_names)
            mu_t, _ = t_scorer.predict_batch(Xt_a)
            Xd_b = compute_base_matrix(d_recs, "donor", feat_names, blocks)
            Xd_a, _ = augment_v02_matrix(Xd_b, feat_names)
            mu_d, _ = d_scorer.predict_batch(Xd_a)
            scored = []
            for (s11, st, cor), mt, md in zip(meta, mu_t, mu_d):
                risk_2ch = math.log10((10.0 ** float(mt)) + 0.05 * (10.0 ** float(md)))
                scored.append({
                    "seq11": s11, "strand": st, "core_start": cor,
                    "mu_tbl": float(mt), "mu_dbl": float(md), "risk_2ch_gamma005": risk_2ch,
                })
            scored.sort(key=lambda x: -x["risk_2ch_gamma005"])
            report["top_offtarget_risks"] = scored[: args.top_k]

    print(json.dumps(report, indent=2))


def _iter_core_hits(seq: str, motif: str):
    i = seq.find(motif)
    while i != -1:
        yield i
        i = seq.find(motif, i + 1)


if __name__ == "__main__":
    main()
