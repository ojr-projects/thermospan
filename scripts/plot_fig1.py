"""Generate Main Fig. 1: IS621 dual-strand architecture, 38,337-oligo panorama, heuristic failures, and censoring spline link."""

from __future__ import annotations

import csv
import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def load_oof_tsv(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mm_l, y_l, m0_l, hero_l = [], [], [], []
    with open(path, "r", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            mm_l.append(int(row["mm"]))
            y_l.append(float(row["y"]))
            m0_l.append(float(row["oof_M0"]))
            hero_l.append(float(row["fullfit_Hero_v02"]))
    return np.asarray(mm_l), np.asarray(y_l), np.asarray(m0_l), np.asarray(hero_l)


def compute_exact_eta_or_invert(
    screen: str,
    model_dict: dict,
    fullfit_mu: np.ndarray,
) -> np.ndarray:
    """Compute exact standardised latent index eta from scratch biophys matrix if available, else invert spline."""
    sm = model_dict["sim_model"]
    col_indices = np.asarray(model_dict["col_indices"], dtype=np.int64)
    biophys_path = fs.SCRATCH_DIR / "processed" / f"{screen}_dev_biophys.tsv"
    if biophys_path.exists():
        # Read only needed columns via header index mapping
        with open(biophys_path, "r", newline="") as f:
            header = f.readline().rstrip("\n").split("\t")
        # Feature columns start after metadata (find exact column names from model_dict["feature_names"])
        fnames = model_dict["feature_names"]
        h_idx = {name: i for i, name in enumerate(header)}
        if all(fn in h_idx for fn in fnames):
            use_cols = [h_idx[fn] for fn in fnames]
            rows = []
            with open(biophys_path, "r", newline="") as f:
                next(f)
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    rows.append([float(parts[c]) for c in use_cols])
            X = np.asarray(rows, dtype=np.float64)
            col_mean = np.asarray(sm["col_mean"], dtype=np.float64)
            col_std = np.asarray(sm["col_std"], dtype=np.float64)
            b = np.asarray(sm["b"], dtype=np.float64)
            eta_raw = ((X - col_mean) / col_std) @ b
            return (eta_raw - float(sm["eta_mean"])) / float(sm["eta_std"])

    # Fallback: invert spline on fine monotone grid
    knots = list(sm["link"]["knots"])
    g_raw = list(sm["link"]["g_raw"])
    y_mean, y_std = float(sm["y_mean"]), float(sm["y_std"])
    grid = np.linspace(-3.8, 3.8, 2000)
    mu_grid = y_mean + y_std * fs.eval_spline(grid, knots, g_raw)
    # Enforce monotone envelope for clean inversion
    mu_mono = np.maximum.accumulate(mu_grid)
    return np.interp(fullfit_mu, mu_mono, grid)


def draw_panel_a_schematic(ax) -> None:
    """Clean vector schematic contrasting CRISPR single-strand R-loop vs IS621 dual-strand internal-loop pairing."""
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    # --- Top box: CRISPR-Cas9 single-strand R-loop ---
    box_c = FancyBboxPatch(
        (0.8, 67.5), 98.4, 30.5,
        boxstyle="round,pad=0.5,rounding_size=2.0",
        facecolor=PAL["panel_bg"], edgecolor="none", linewidth=0,
    )
    ax.add_patch(box_c)
    ax.text(3.0, 96.2, "CRISPR–Cas9: single-strand displaced R-loop", fontsize=6.1,
            fontweight="bold", color=PAL["ink"], va="top", ha="left")

    # Top DNA strand (displaced ssDNA bubble)
    xs_top = np.linspace(14, 86, 80)
    ys_top = np.where((xs_top > 30) & (xs_top < 70),
                      79.2 + 5.8 * np.sin(np.pi * (xs_top - 30) / 40.0), 79.2)
    ax.plot(xs_top, ys_top, color=PAL["slate"], lw=1.3, solid_capstyle="round")
    ax.text(50, 86.2, "Displaced non-target ssDNA", fontsize=5.15, color=PAL["ink"],
            ha="center", va="bottom", fontstyle="italic")

    # Bottom DNA strand + single sgRNA strand hybridised
    ax.plot([14, 86], [73.0, 73.0], color=PAL["ink"], lw=1.3, solid_capstyle="round")
    ax.plot([31, 69], [76.2, 76.2], color=PAL["crispr"], lw=1.75, solid_capstyle="round")
    for xtick in np.linspace(33, 67, 13):
        ax.plot([xtick, xtick], [73.4, 75.8], color=PAL["crispr"], lw=0.65, alpha=0.85)
    ax.text(28.5, 76.2, "sgRNA", fontsize=5.3, fontweight="bold", color=PAL["ink"], ha="right", va="center")
    ax.text(87.2, 79.2, "3′", fontsize=4.9, color=PAL["ink"], va="center")
    ax.text(87.2, 73.0, "5′", fontsize=4.9, color=PAL["ink"], va="center")
    ax.text(50, 68.4, "One RNA:DNA hybrid  •  one displaced strand", fontsize=5.15,
            color=PAL["ink"], ha="center", va="bottom")

    # --- Middle box: IS621 dual-strand internal-loop pairing ---
    box_i = FancyBboxPatch(
        (0.8, 21.5), 98.4, 43.0,
        boxstyle="round,pad=0.5,rounding_size=2.0",
        facecolor=PAL["tint_slate"], edgecolor="none", linewidth=0,
    )
    ax.add_patch(box_i)
    ax.text(3.0, 63.0, "IS621 bridge RNA: simultaneous dual-strand pairing", fontsize=6.1,
            fontweight="bold", color=PAL["ink"], va="top", ha="left")

    # DNA top strand (5'->3') and bottom strand (3'->5') unwound around central CT core
    ax.plot([8, 20], [49.0, 49.0], color=PAL["slate"], lw=1.25)
    ax.plot([8, 20], [34.5, 34.5], color=PAL["ink"], lw=1.25)
    ax.plot([20, 83], [52.0, 52.0], color=PAL["ink"], lw=1.3)       # top DNA strand
    ax.plot([20, 83], [31.8, 31.8], color=PAL["ink"], lw=1.3)       # bottom DNA strand
    ax.plot([83, 93], [49.0, 49.0], color=PAL["slate"], lw=1.25)
    ax.plot([83, 93], [34.5, 34.5], color=PAL["ink"], lw=1.25)
    ax.plot([20, 20], [49.0, 52.0], color=PAL["ink"], lw=1.05)
    ax.plot([20, 20], [34.5, 31.8], color=PAL["ink"], lw=1.05)
    ax.plot([83, 83], [49.0, 52.0], color=PAL["ink"], lw=1.05)
    ax.plot([83, 83], [34.5, 31.8], color=PAL["ink"], lw=1.05)

    # Central CT dinucleotide core highlight (p8-p9, x=52..60.5)
    core_rect = FancyBboxPatch(
        (51.8, 30.0), 8.8, 23.8,
        boxstyle="round,pad=0.2,rounding_size=1.2",
        facecolor=PAL["tint_ochre"], edgecolor="none", linewidth=0, zorder=2,
    )
    ax.add_patch(core_rect)
    ax.text(56.2, 41.9, "CT\ncore\np8–p9", fontsize=4.95, fontweight="bold",
            color=PAL["ink"], ha="center", va="center", zorder=4)

    # Left arm: bottom strand RNA:DNA hybrid spans ALL of p1-p7 (LTG/LDG);
    # Top strand carries handshake guide HSG at p6-p7 (opposite p6-p7 of LTG/LDG)
    ax.plot([21.5, 50.6], [36.0, 36.0], color=PAL["hero"], lw=2.0, solid_capstyle="round", zorder=3)
    for xtick in np.linspace(23.2, 48.8, 7):
        ax.plot([xtick, xtick], [32.2, 35.6], color=PAL["hero"], lw=0.75, zorder=3)
    ax.text(36.0, 38.0, "LTG / LDG", fontsize=5.1, fontweight="bold", color=PAL["ink"], ha="center", va="bottom")
    ax.text(36.0, 29.8, "p1–p7", fontsize=4.85, color=PAL["ink"], ha="center", va="top")

    # Top strand handshake guide (HSG, p6-p7) paired with TOP DNA strand
    ax.plot([42.6, 50.6], [47.8, 47.8], color=PAL["hero_ext14"], lw=2.0, solid_capstyle="round", zorder=3)
    for xtick in [44.6, 48.6]:
        ax.plot([xtick, xtick], [48.2, 51.6], color=PAL["hero_ext14"], lw=0.85, zorder=3)
    ax.text(46.6, 45.4, "HSG", fontsize=5.1, fontweight="bold", color=PAL["ink"], ha="center", va="top")
    ax.text(46.6, 53.5, "p6–p7", fontsize=4.75, color=PAL["ink"], ha="center", va="bottom")

    # Right arm: top strand RNA:DNA hybrid (RTG/RDG p10-p11 solid + p12-p14 dashed)
    ax.plot([61.8, 70.6], [47.8, 47.8], color=PAL["donor"], lw=2.0, solid_capstyle="round", zorder=3)
    ax.plot([72.0, 81.2], [47.8, 47.8], color=PAL["donor"], lw=1.45, linestyle="--", solid_capstyle="round", zorder=3)
    for xtick in [64.2, 68.5]:
        ax.plot([xtick, xtick], [48.2, 51.6], color=PAL["donor"], lw=0.85, zorder=3)
    for xtick in [73.8, 76.8, 79.8]:
        ax.plot([xtick, xtick], [48.2, 51.6], color=PAL["donor"], lw=0.65, alpha=0.65, linestyle=":", zorder=3)
    ax.text(71.5, 45.4, "RTG / RDG", fontsize=5.1, fontweight="bold", color=PAL["ink"], ha="center", va="top")
    ax.text(66.4, 53.5, "p10–11", fontsize=4.75, color=PAL["ink"], ha="center", va="bottom")
    ax.text(77.2, 53.5, "p12–14", fontsize=4.75, color=PAL["ink"], ha="center", va="bottom")

    # Strand labels
    ax.text(7.0, 49.0, "Top", fontsize=4.8, color=PAL["ink"], ha="right", va="center")
    ax.text(7.0, 34.5, "Bot.", fontsize=4.8, color=PAL["ink"], ha="right", va="center")
    ax.text(94.0, 49.0, "3′", fontsize=4.8, color=PAL["ink"], ha="left", va="center")
    ax.text(94.0, 34.5, "5′", fontsize=4.8, color=PAL["ink"], ha="left", va="center")
    ax.text(50.0, 22.3, "177-nt bridge RNA internal loop pairs both DNA strands around CT",
            fontsize=5.0, color=PAL["ink"], ha="center", va="bottom")

    # --- Bottom compact architecture strip: 4 biophysical blocks -> eta -> g(eta) ---
    blocks = [
        (1.0, 21.5, "177-nt loop\nunfolding", PAL["tint_slate"]),
        (24.5, 22.5, "Dual-strand\nstacking", PAL["tint_plum"]),
        (49.0, 22.0, "16-state\nmismatches", PAL["tint_terra"]),
        (73.5, 25.5, "Latent index η\n→ spline g(η)", PAL["tint_sage"]),
    ]
    for x0, w, txt, fc in blocks:
        p = FancyBboxPatch(
            (x0, 2.0), w, 16.0,
            boxstyle="round,pad=0.35,rounding_size=1.5",
            facecolor=fc, edgecolor="none", linewidth=0,
        )
        ax.add_patch(p)
        ax.text(x0 + w / 2.0, 10.0, txt, fontsize=5.15, fontweight="bold",
                color=PAL["ink"], ha="center", va="center")
    for xarr in [22.8, 47.3, 71.4]:
        ax.annotate(
            "", xy=(xarr + 1.8, 10.0), xytext=(xarr - 0.1, 10.0),
            arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.2", color=PAL["muted"], lw=0.8),
        )


def draw_panel_b_panorama(ax_t, ax_d, mm_t, y_t, mm_d, y_d, rep_qc, audit2, audit3) -> None:
    """Mandatory shape-of-the-data panorama: distributions, zero-floor censoring, and reliability ceilings."""
    # Exact corpus counts loaded from audit2/audit3 + dev
    n_t_total = len(y_t) + audit2["screens"]["target"]["n_total"] + audit3["screens"]["target"]["n_total"]
    n_d_total = len(y_d) + audit2["screens"]["donor"]["n_total"] + audit3["screens"]["donor"]["n_total"]
    # Two-replicate Spearman-Brown & single-rep r12^2 from DATA_QC / v01_donor_replicates_qc.json
    # Donor exact from v01_donor_replicates_qc.json; Target from DATA_QC Table 1
    d_sb = [
        rep_qc["strata"]["mm0"]["r2_ceil_2rep_sb"],
        rep_qc["strata"]["mm1"]["r2_ceil_2rep_sb"],
        rep_qc["strata"]["mm2"]["r2_ceil_2rep_sb"],
    ]
    d_r12 = [
        rep_qc["strata"]["mm0"]["r2_rep_single"],
        rep_qc["strata"]["mm1"]["r2_rep_single"],
        rep_qc["strata"]["mm2"]["r2_rep_single"],
    ]
    # Target replicate ceilings verified in DATA_QC.md
    t_sb = [0.9351, 0.7844, None]
    t_r12 = [0.7713, 0.4164, 0.1715]

    rng = np.random.default_rng(2026)
    strata_vals = [0, 1, 2]
    strata_labels = ["Matched", "Single\nmismatch", "Double\nmismatch"]
    strata_cols = [PAL["mm0"], PAL["mm1"], PAL["mm2"]]

    for ax, screen_title, n_tot, mm_arr, y_arr, sb_vals, r12_vals, accent in [
        (ax_t, f"Target × TBL\n(dev. n = {len(y_t):,} of {n_t_total:,})", n_t_total, mm_t, y_t, t_sb, t_r12, PAL["target"]),
        (ax_d, f"Donor × DBL\n(dev. n = {len(y_d):,} of {n_d_total:,})", n_d_total, mm_d, y_d, d_sb, d_r12, PAL["donor"]),
    ]:
        fs.clean_ax(ax, grid="y")
        ax.set_title(screen_title, fontsize=5.9, fontweight="bold", color=PAL["ink"], pad=3.0, loc="left")

        for idx, (mval, col) in enumerate(zip(strata_vals, strata_cols)):
            sub = y_arr[mm_arr == mval]
            zero_frac = float(np.mean(sub == 0.0))
            pos = sub[sub > 0.0]

            # Subsampled raw strip points (right side of violin) for authentic density texture
            n_show = min(220, len(sub))
            sample_y = rng.choice(sub, size=n_show, replace=False)
            jitter = rng.uniform(0.06, 0.28, size=n_show)
            ax.scatter(
                idx + jitter, sample_y,
                s=2.8, color=col, alpha=0.22, edgecolors="none", rasterized=True, zorder=2,
            )

            # Half-violin density on left side for positive observations
            if len(pos) > 10:
                vp = ax.violinplot([sub], positions=[idx], widths=0.58, showmeans=False, showmedians=False, showextrema=False)
                for body in vp["bodies"]:
                    m = body.get_paths()[0].vertices
                    m[:, 0] = np.clip(m[:, 0], idx - 0.34, idx)
                    body.set_facecolor(col)
                    body.set_edgecolor(col)
                    body.set_linewidth(0.5)
                    body.set_alpha(0.32)

            # Crisp IQR bar + median dot at x=idx
            q25, q50, q75 = np.percentile(sub, [25, 50, 75])
            ax.plot([idx, idx], [q25, q75], color=PAL["ink"], lw=1.6, zorder=4)
            ax.scatter([idx], [q50], s=14, color=PAL["white"], edgecolor=PAL["ink"], linewidth=0.9, zorder=5)

            # Zero-floor censoring pill bar at y = -0.35
            z_h = zero_frac * 0.65
            ax.bar(idx, -z_h, bottom=-0.06, width=0.42, color=col, alpha=0.82, edgecolor=PAL["ink"], linewidth=0.45, zorder=3)
            ax.text(
                idx, -0.06 - z_h - 0.08, f"{zero_frac * 100:.1f}%",
                ha="center", va="top", fontsize=5.2, fontweight="bold", color=PAL["ink"],
            )

            # Top annotation of reliability ceilings (2-rep SB vs single-rep r12^2)
            if sb_vals[idx] is not None:
                lbl_c = f"SB {sb_vals[idx]:.2f}\nr²₁₂ {r12_vals[idx]:.2f}"
            else:
                lbl_c = f"r²₁₂ {r12_vals[idx]:.2f}"
            ax.text(idx, 3.68, lbl_c, ha="center", va="top", fontsize=4.85, color=PAL["ink"],
                    bbox=dict(boxstyle="round,pad=0.16", fc=PAL["panel_bg"], ec="none", lw=0))

        ax.axhline(0.0, color=PAL["ink"], lw=0.75, linestyle="-", zorder=3)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(strata_labels, fontsize=5.7)
        ax.set_xlim(-0.55, 2.55)
        ax.set_ylim(-0.78, 3.82)
        ax.set_yticks([0, 1, 2, 3])
        if ax is ax_t:
            ax.set_ylabel("Activity, log₁₀(CPM + 1)", fontsize=fs.AXIS_LABEL_FS)
            ax.text(-0.50, -0.45, "Zero\nfloor", fontsize=5.0, fontweight="bold", color=PAL["ink"], ha="left", va="center")
        else:
            ax.set_yticklabels([])


def draw_panel_c_heuristics(ax_top, ax_bot, field_bl, audit2, audit3, cld319) -> None:
    """Contrast existing published heuristics (BridgeRNADesigner, BridgeEvaluator, CRISPRoff) vs ThermoSpan."""
    fs.clean_ax(ax_top, grid="x")

    # Panel c-top: Matched-guide zero-shot Spearman rho across Dev, Val, Test
    t_be_rhos = [
        field_bl["target_dev"]["zero_shot_spearman"]["BridgeEvaluator_RNAforester_sim_rho"]["mm0"],
        audit2["screens"]["target"]["ZeroShot_Field_Spearman"]["BridgeEvaluator_RNAforester_sim_mm0"],
        audit3["screens"]["target"]["ZeroShot_Field_Spearman"]["BridgeEvaluator_RNAforester_sim_mm0"],
    ]
    d_be_rhos = [
        field_bl["donor_dev"]["zero_shot_spearman"]["BridgeEvaluator_RNAforester_sim_rho"]["mm0"],
        audit2["screens"]["donor"]["ZeroShot_Field_Spearman"]["BridgeEvaluator_RNAforester_sim_mm0"],
        audit3["screens"]["donor"]["ZeroShot_Field_Spearman"]["BridgeEvaluator_RNAforester_sim_mm0"],
    ]
    t_cr_rhos = [
        field_bl["target_dev"]["zero_shot_spearman"]["CRISPRoff_Unfitted_NegDGphys_rho"]["mm0"],
        audit2["screens"]["target"]["ZeroShot_Field_Spearman"]["CRISPRoff_NegDGphys_mm0"],
        audit3["screens"]["target"]["ZeroShot_Field_Spearman"]["CRISPRoff_NegDGphys_mm0"],
    ]
    d_cr_rhos = [
        field_bl["donor_dev"]["zero_shot_spearman"]["CRISPRoff_Unfitted_NegDGphys_rho"]["mm0"],
        audit2["screens"]["donor"]["ZeroShot_Field_Spearman"]["CRISPRoff_NegDGphys_mm0"],
        audit3["screens"]["donor"]["ZeroShot_Field_Spearman"]["CRISPRoff_NegDGphys_mm0"],
    ]
    t_hero_rho = field_bl["target_dev"]["cv_10fold"]["Hero_v02"]["spearman_mm0"]
    d_hero_rho = field_bl["donor_dev"]["cv_10fold"]["Hero_v02"]["spearman_mm0"]

    # Plot Cleveland range-and-dot strip (zero bar charts)
    rows = [
        ("BridgeEvaluator\nnative-fold sim.", t_be_rhos, d_be_rhos, PAL["be"]),
        ("CRISPRoff\nphysical ΔG", t_cr_rhos, d_cr_rhos, PAL["crispr"]),
        ("ThermoSpan\n(CV)", [t_hero_rho], [d_hero_rho], PAL["hero"]),
    ]
    y_pos = np.array([2.0, 1.0, 0.0])
    markers = ["o", "s", "^"]

    ax_top.axvline(0.0, color=PAL["ink"], lw=0.75, linestyle="--", alpha=0.8)
    ax_top.axvspan(-0.24, 0.0, color=PAL["tint_fail"], alpha=0.65, zorder=0)

    for yi, (lbl, t_vals, d_vals, col) in zip(y_pos, rows):
        # Target row (+0.16) and Donor row (-0.16): stem from 0.0 + split range + markers
        t_mean = float(np.mean(t_vals))
        d_mean = float(np.mean(d_vals))
        # Dot-and-range strip only: stems back to zero would read as bars and would let the
        # 0.81 ThermoSpan rows swamp the small signed heuristic correlations that carry the point.
        ax_top.plot([-0.26, 0.96], [yi + 0.16, yi + 0.16], color=PAL["light_grey"], lw=0.4,
                    linestyle=(0, (1.0, 1.8)), zorder=1)
        ax_top.plot([-0.26, 0.96], [yi - 0.16, yi - 0.16], color=PAL["light_grey"], lw=0.4,
                    linestyle=(0, (1.0, 1.8)), zorder=1)
        if len(t_vals) > 1:
            ax_top.plot([min(t_vals), max(t_vals)], [yi + 0.16, yi + 0.16], color=PAL["target"],
                        lw=1.9, alpha=0.5, solid_capstyle="round", zorder=3)
            ax_top.plot([min(d_vals), max(d_vals)], [yi - 0.16, yi - 0.16], color=PAL["donor"],
                        lw=1.9, alpha=0.5, solid_capstyle="round", zorder=3)
        for k, v in enumerate(t_vals):
            ax_top.scatter([v], [yi + 0.16], s=20, marker=markers[k], color=PAL["target"], edgecolor=PAL["white"], lw=0.45, zorder=5)
        for k, v in enumerate(d_vals):
            ax_top.scatter([v], [yi - 0.16], s=20, marker=markers[k], color=PAL["donor"], edgecolor=PAL["white"], lw=0.45, zorder=5)

    # Direct annotations
    ax_top.text(-0.025, 2.40, "Negative on Target\n(−0.11 to −0.15)", fontsize=4.35, fontweight="bold",
                color=PAL["ink"], ha="right", va="bottom", zorder=6,
                bbox=dict(boxstyle="round,pad=0.14", fc=PAL["white"], ec="none", alpha=0.95))
    ax_top.text(0.20, 1.80, "+0.12 to +0.16\n(Donor)", fontsize=4.8, color=PAL["ink"], ha="left", va="center")
    ax_top.text(t_hero_rho + 0.025, 0.16, f"{t_hero_rho:.2f}", fontsize=5.2, fontweight="bold", color=PAL["ink"], va="center")
    ax_top.text(d_hero_rho + 0.025, -0.16, f"{d_hero_rho:.2f}", fontsize=5.2, fontweight="bold", color=PAL["ink"], va="center")

    ax_top.set_yticks(y_pos)
    ax_top.set_yticklabels([r[0] for r in rows], fontsize=5.6)
    ax_top.set_xlim(-0.30, 0.96)
    ax_top.set_ylim(-0.48, 2.90)
    ax_top.set_xlabel("Matched-guide rank correlation (Spearman ρ)", fontsize=fs.AXIS_LABEL_FS - 0.2)

    # Compact inline legend placed in open middle-right zone (next to CRISPRoff)
    h_t = ax_top.scatter([], [], s=15, marker="o", color=PAL["target"], label="Target")
    h_d = ax_top.scatter([], [], s=15, marker="o", color=PAL["donor"], label="Donor")
    h_m0 = ax_top.scatter([], [], s=13, marker="o", color=PAL["muted"], label="Dev.")
    h_m1 = ax_top.scatter([], [], s=13, marker="s", color=PAL["muted"], label="Val.")
    h_m2 = ax_top.scatter([], [], s=13, marker="^", color=PAL["muted"], label="Test")
    ax_top.legend(handles=[h_t, h_d, h_m0, h_m1, h_m2], loc="center right",
                  bbox_to_anchor=(1.01, 0.56), ncol=2,
                  fontsize=4.9, handletextpad=0.22, columnspacing=0.55, borderaxespad=0.15)

    # Panel c-bottom: Random-anchored diverging lollipop plot for dead-guide failure rate (top 1/20)
    fs.clean_ax(ax_bot, grid="x")
    wt_t = field_bl["target_dev"]["wetlab_top_k_mm0_cpm_enrichment"]
    dead_be = wt_t["methods"]["BridgeEvaluator_RNAforester_Sim"]["pool20_pick_top1_dead_frac"] * 100.0
    dead_rand = wt_t["baseline_dead_guide_frac"] * 100.0
    dead_cr = wt_t["methods"]["CRISPRoff_Unfitted_NegDGphys"]["pool20_pick_top1_dead_frac"] * 100.0
    dead_m0 = wt_t["methods"]["M0_B54_Base"]["pool20_pick_top1_dead_frac"] * 100.0
    dead_hero = wt_t["methods"]["BiophysSIM_Hero_v02"]["pool20_pick_top1_dead_frac"] * 100.0

    # Also grab BridgeRNADesigner matched-guide R^2 from cld319
    b0_t = [m for m in cld319["target_dev_cv"] if m["model"] == "B0_BridgeDesigner"][0]

    items_dead = [
        ("BridgeEvaluator", dead_be, PAL["be"]),
        ("Random guide", dead_rand, PAL["muted"]),
        ("CRISPRoff ΔG", dead_cr, PAL["crispr"]),
        ("Mononucleotide", dead_m0, PAL["m0"]),
        ("ThermoSpan", dead_hero, PAL["hero"]),
    ]
    yb = np.arange(len(items_dead))[::-1].astype(float)
    ax_bot.axvspan(dead_rand, 82.0, color=PAL["tint_fail"], alpha=0.55, zorder=0)
    ax_bot.axvspan(0.0, dead_rand, color=PAL["tint_sage"], alpha=0.55, zorder=0)
    ax_bot.axvline(dead_rand, color=PAL["muted"], lw=0.85, linestyle="--", zorder=2)

    for yi, (lbl, val, col) in zip(yb, items_dead):
        if lbl == "Random guide":
            ax_bot.scatter([val], [yi], s=28, marker="D", color=PAL["white"], edgecolor=PAL["muted"], lw=1.1, zorder=5)
            ax_bot.text(val + 2.2, yi, f"{val:.1f}% (baseline)", va="center", ha="left", fontsize=5.0,
                        fontstyle="italic", color=PAL["ink"])
        else:
            ax_bot.plot([dead_rand, val], [yi, yi], color=col, lw=1.75, alpha=0.88, zorder=3)
            ax_bot.scatter([val], [yi], s=32, marker="o", color=col, edgecolor=PAL["white"], lw=0.55, zorder=5)
            if val > dead_rand:
                ax_bot.text(val + 2.0, yi, f"{val:.1f}%", va="center", ha="left", fontsize=5.3, fontweight="bold", color=PAL["ink"])
            else:
                # Place percentage cleanly to the left or right of dot depending on room
                if val >= 15.0:
                    ax_bot.text(val - 2.2, yi, f"{val:.1f}%", va="center", ha="right", fontsize=5.2, color=PAL["ink"])
                else:
                    ax_bot.text(val + 1.5, yi + 0.16, f"{val:.1f}%", va="bottom", ha="left", fontsize=5.2,
                                fontweight="bold" if lbl == "ThermoSpan" else "normal", color=PAL["ink"])

    ax_bot.set_yticks(yb)
    ax_bot.set_yticklabels([x[0] for x in items_dead], fontsize=5.5)
    ax_bot.set_xlim(0, 82)
    ax_bot.set_ylim(-0.45, 4.65)
    ax_bot.set_xlabel("Inactive target guides picked (% in top 1/20)", fontsize=fs.AXIS_LABEL_FS - 0.2)
    ax_bot.text(
        80.5, 0.15,
        f"BridgeRNADesigner rules:\nR² = {b0_t['r2_mm0']:.2f} (matched)",
        fontsize=4.9, color=PAL["ink"], ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.2", fc=PAL["panel_bg"], ec="none", lw=0),
    )


def draw_panel_d_spline(ax_t, ax_d, go_models, v02_sum, mm_t, y_t, hero_t, mm_d, y_d, hero_d, audit3) -> None:
    """Inner mechanism: frozen smooth cubic-spline link g(eta) absorbing floor censoring."""
    diag = v02_sum["full_dev_diagnostics"]
    eta_t = compute_exact_eta_or_invert("target", go_models["target_hero"], hero_t)
    eta_d = compute_exact_eta_or_invert("donor", go_models["donor_hero"], hero_d)

    rng = np.random.default_rng(7)
    specs = [
        (
            ax_t, "Target spline link", go_models["target_hero"], eta_t, mm_t, y_t, PAL["target"],
            f"Non-neg. slope: {diag['target_spline_frac_nonneg']*100:.1f}%\nMin. slope: {diag['target_spline_min_dydx']:.4f}",
            f"Tree collapse on\ndouble mismatch:\nR² = {audit3['screens']['target']['GBDT_Seq72_Plus_BiophysCtrl']['r2_mm2']:.2f}",
        ),
        (
            ax_d, "Donor spline link", go_models["donor_hero"], eta_d, mm_d, y_d, PAL["donor"],
            f"Strictly monotone:\n{diag['donor_spline_frac_nonneg']*100:.0f}% pos. slope\n(min. +{diag['donor_spline_min_dydx']:.4f})",
            None,
        ),
    ]

    for ax, title, mdict, eta, mm_arr, y_arr, accent, mono_note, collapse_note in specs:
        fs.clean_ax(ax, grid="both")
        ax.set_title(title, fontsize=6.4, fontweight="bold", color=PAL["ink"], pad=3.0, loc="left")
        sm = mdict["sim_model"]
        knots = list(sm["link"]["knots"])
        g_raw = list(sm["link"]["g_raw"])
        y_mean, y_std = float(sm["y_mean"]), float(sm["y_std"])

        # Shade sub-floor saturation zone
        ax.axvspan(-3.0, -0.8, color=PAL["neutral_band"], alpha=0.8, zorder=0)

        # Scatter stratified subsample (all mm=2, subsample mm=0/1)
        for mval, col, lbl, nmax, alph in [
            (2, PAL["mm2"], "Double mismatch", 450, 0.35),
            (1, PAL["mm1"], "Single mismatch", 650, 0.22),
            (0, PAL["mm0"], "Matched guide", 750, 0.22),
        ]:
            idx = np.where(mm_arr == mval)[0]
            if len(idx) > nmax:
                idx = rng.choice(idx, size=nmax, replace=False)
            ax.scatter(
                eta[idx], y_arr[idx],
                s=3.5, color=col, alpha=alph, edgecolors="none", rasterized=True, label=lbl, zorder=2,
            )

        # Exact frozen cubic spline curve + knot ticks
        eg = np.linspace(-2.6, 2.9, 400)
        yg = y_mean + y_std * fs.eval_spline(eg, knots, g_raw)
        yk = y_mean + y_std * fs.eval_spline(np.asarray(knots), knots, g_raw)
        ax.plot(eg, yg, color=PAL["ink"], lw=1.75, zorder=5, label="Cubic-spline link g(η)")
        ax.scatter(knots, yk, s=11, color=PAL["white"], edgecolor=PAL["ink"], lw=0.75, zorder=6)

        ax.axhline(0.0, color=PAL["muted"], lw=0.6, linestyle=":", zorder=1)
        ax.set_xlim(-2.65, 2.95)
        ax.set_ylim(-0.18, 3.65)
        ax.set_xlabel("")
        if ax is ax_t:
            ax.set_ylabel("Observed log₁₀(CPM + 1)", fontsize=fs.AXIS_LABEL_FS)
            ax.text(-2.50, 2.85, mono_note, fontsize=4.9, color=PAL["ink"], va="top", ha="left",
                    bbox=dict(boxstyle="round,pad=0.2", fc=PAL["white"], ec=PAL["hairline"], lw=0.45, alpha=0.92))
            if collapse_note:
                ax.annotate(
                    collapse_note, xy=(-1.55, 0.16), xytext=(-2.48, 1.55),
                    fontsize=4.8, fontweight="bold", color=PAL["ink"], ha="left", va="center",
                    bbox=dict(boxstyle="round,pad=0.18", fc=PAL["white"], ec=PAL["gbdt"], lw=0.55),
                    arrowprops=dict(arrowstyle="->", color=PAL["gbdt"], lw=0.75, connectionstyle="arc3,rad=0.15"),
                )
        else:
            ax.set_yticklabels([])
            ax.text(-2.50, 3.45, mono_note, fontsize=4.9, color=PAL["ink"], va="top", ha="left",
                    bbox=dict(boxstyle="round,pad=0.2", fc=PAL["white"], ec=PAL["hairline"], lw=0.45, alpha=0.92))
            ax.annotate(
                "Floor-censoring\nsaturation zone", xy=(-1.40, 0.14), xytext=(-1.22, 1.38),
                fontsize=4.8, fontstyle="italic", color=PAL["ink"], ha="center", va="center",
                arrowprops=dict(arrowstyle="->", color=PAL["muted"], lw=0.65),
            )
            h_leg = [
                ax.scatter([], [], s=14, color=PAL["mm0"], label="Matched"),
                ax.scatter([], [], s=14, color=PAL["mm1"], label="Single mm."),
                ax.scatter([], [], s=14, color=PAL["mm2"], label="Double mm."),
            ]
            ax.legend(handles=h_leg, loc="upper left", bbox_to_anchor=(0.01, 0.72),
                      fontsize=4.9, handletextpad=0.2, borderaxespad=0.15)


def main() -> None:
    go_models = json.loads((fs.RESULTS_DIR / "v03_go_frozen_models.json").read_text())
    v02_sum = json.loads((fs.RESULTS_DIR / "v02_biophys_summary.json").read_text())
    field_bl = json.loads((fs.RESULTS_DIR / "v03_field_baselines.json").read_text())
    audit2 = json.loads((fs.RESULTS_DIR / "audit2_val_dev_confirmatory.json").read_text())
    audit3 = json.loads((fs.RESULTS_DIR / "audit3_vault_final_confirmatory.json").read_text())
    rep_qc = json.loads((fs.RESULTS_DIR / "v01_donor_replicates_qc.json").read_text())
    cld319 = json.loads((fs.CLD319_RESULTS_DIR / "v01_falsification.json").read_text())

    mm_t, y_t, _, hero_t = load_oof_tsv(fs.RESULTS_DIR / "target_dev_v02_oof.tsv")
    mm_d, y_d, _, hero_d = load_oof_tsv(fs.RESULTS_DIR / "donor_dev_v02_oof.tsv")

    fig = fs.make_figure(plot_height_mm=142.0)

    # Independent sub-grids so Panel a uses full left width while Panel c has roomy y-tick margin
    gs_a = gridspec.GridSpec(1, 1, figure=fig, left=0.032, right=0.465, top=0.925, bottom=0.555)
    gs_b = gridspec.GridSpec(1, 2, figure=fig, left=0.545, right=0.985, top=0.875, bottom=0.565, wspace=0.09)
    gs_c = gridspec.GridSpec(2, 1, figure=fig, left=0.145, right=0.465, top=0.440, bottom=0.068, height_ratios=[1.12, 0.96], hspace=0.48)
    gs_d = gridspec.GridSpec(1, 2, figure=fig, left=0.545, right=0.985, top=0.425, bottom=0.075, wspace=0.09)

    # Panel a: Dual-strand schematic
    ax_a = fig.add_subplot(gs_a[0, 0])
    draw_panel_a_schematic(ax_a)
    fs.panel_label(ax_a, "a", "Dual-strand IS621 architecture and ThermoSpan structure", x_letter=-0.04, y_letter=1.03, x_sub=0.02, y_sub=1.02)

    # Panel b: Split Target & Donor panorama
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])
    draw_panel_b_panorama(ax_b1, ax_b2, mm_t, y_t, mm_d, y_d, rep_qc, audit2, audit3)
    fs.panel_label(ax_b1, "b", "Recombination landscape (dev. of 38,337 pairs)", x_letter=-0.28, y_letter=1.15, x_sub=-0.04, y_sub=1.14)

    # Panel c: Heuristic failures (top correlation, bottom dead-guide rate)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[1, 0])
    draw_panel_c_heuristics(ax_c1, ax_c2, field_bl, audit2, audit3, cld319)
    fs.panel_label(ax_c1, "c", "Failure of published heuristic scorers", x_letter=-0.39, y_letter=1.18, x_sub=-0.26, y_sub=1.17)

    # Panel d: Cubic-spline censoring links (Target & Donor)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])
    draw_panel_d_spline(ax_d1, ax_d2, go_models, v02_sum, mm_t, y_t, hero_t, mm_d, y_d, hero_d, audit3)
    fs.panel_label(ax_d1, "d", "Smooth cubic-spline link absorbs zero-floor censoring", x_letter=-0.28, y_letter=1.12, x_sub=-0.04, y_sub=1.11)
    # Single shared x-axis label centered across ax_d1 and ax_d2
    fig.text(0.765, 0.018, "Latent thermodynamic index η (s.d.)", fontsize=fs.AXIS_LABEL_FS,
             color=PAL["ink"], ha="center", va="bottom")

    # Canonical §6.4 baked-in legend
    title = "Fig. 1 | Dual-strand IS621 pairing geometry, recombination landscape, heuristic failures and censoring link."
    overview = (
        "Across 38,337 in-cell *E. coli* plasmid recombination pairs (17,400 target-loop and 20,937 donor-loop oligos across 8,166 sequence families), "
        "quantitative activity is shaped by simultaneous dual-strand RNA:DNA hybridisation and severe detection-floor zero inflation."
    )
    panels = [
        (
            "a)",
            "Structural contrast between a single-stranded CRISPR–Cas9 R-loop with a displaced DNA strand (top) and the IS621 177-nt bridge RNA internal loop (middle), "
            "which base-pairs simultaneously to bottom-strand left guides (LTG or LDG, positions 1–7) and top-strand handshake guide (HSG, positions 6–7) and right guides "
            "(RTG or RDG, positions 10–11, with extended right-arm positions 12–14) flanking the central CT dinucleotide core (positions 8–9). "
            "Four biophysical energy blocks project onto a single latent thermodynamic index η mapped through a smooth cubic-spline link *g*(η) (bottom)."
        ),
        (
            "b)",
            "Empirical recombination efficiency (log₁₀(CPM + 1)) across matched guides, single mismatches and double mismatches in the development cohorts "
            "(*n* = 9,016 of 17,400 Target; *n* = 10,603 of 20,937 Donor; half-violins, interquartile bars, white medians and subsampled oligos), paired with "
            "below-axis bars showing development detection-floor zero fractions (Target: 0.4% to 2.4%; Donor: 13.8% to 62.0%). Boxes above each stratum report "
            "development two-replicate Spearman–Brown reliability ceilings (SB) alongside pairwise inter-replicate *R*² (*r*²₁₂)."
        ),
        (
            "c)",
            "Performance of existing heuristic scorers. Top: dot-and-range strip of matched-guide Spearman rank correlation across "
            "development (circles), frozen validation (squares) and frozen test (triangles) sets shows BridgeEvaluator native-fold similarity "
            "correlates negatively with Target activity (−0.11 to −0.15) despite weak positive correlation on Donor (+0.12 to +0.16), whereas "
            "unfitted CRISPRoff physical ΔG captures only modest rank signal relative to ThermoSpan. Bottom: random-anchored diverging lollipop "
            "plot of inactive (< 10 CPM) target-guide selection rates when picking the top-ranked guide from pools of 20 matched candidates (BridgeEvaluator "
            "picks 64.7% inactive (< 10 CPM) guides versus 53.5% random baseline and 4.1% for ThermoSpan; BridgeRNADesigner binary rules explain negative matched-guide "
            "variance, *R*² = −0.23)."
        ),
        (
            "d)",
            "Frozen cubic-spline censoring links mapping latent thermodynamic index η to observed log₁₀(CPM + 1) across Target (left) and Donor (right) development oligos "
            "(nine spline knots shown as open circles). Smooth saturation into the detection floor prevents the sub-floor tree collapse observed for gradient-boosted trees "
            "on double mismatches (test *R*² = −0.45). Donor is strictly monotone (100% positive slope, minimum +0.0026), whereas Target displays negligible local flattening "
            "near the floor plateau (70.3% non-negative slope, minimum −0.0038)."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig1")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
