"""Generate Main Fig. 3: UV-melting mismatch chemistry, PDB 8WT6/8WT7/8WT8 cryo-EM positional anatomy,
nonlinear unfolding Goldilocks cliff, and asymmetric cis cross-loop sequestration."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def format_rna_dna_pair(raw: str) -> str:
    """Convert JSON key like 'rT:dG' into canonical RNA:DNA notation 'rU·dG'."""
    r_part, d_part = raw.split(":")
    if r_part == "rT":
        r_part = "rU"
    return f"{r_part}·{d_part}"


def pair_category_color(raw: str) -> str:
    if raw in ("rG:dT", "rT:dG"):
        return PAL["hero_ext14"]  # Wobble
    if raw in ("rC:dC", "rT:dC", "rC:dT", "rT:dT"):
        return PAL["gbdt"]        # Pyrimidine-pyrimidine clash
    if raw in ("rA:dA", "rG:dG", "rA:dG", "rG:dA"):
        return PAL["hero"]        # Purine-purine
    return PAL["donor"]           # Purine-pyrimidine non-wobble (rA:dC, rC:dA)


def main() -> None:
    mech = json.loads((fs.RESULTS_DIR / "m02_p1_mechanistic_anatomy.json").read_text())

    fig = fs.make_figure(plot_height_mm=158.0)

    # Top row: Panel a (Target + Donor UV-melting) | Panel b (Cryo-EM ruler + p1-p11 drop & punp)
    # Bottom row: Panel c (Goldilocks unfolding deciles) | Panel d (Asymmetric cis sequestration + Guo post-Csy4 split)
    gs_a = gridspec.GridSpec(1, 2, figure=fig, left=0.068, right=0.510, top=0.900, bottom=0.555, wspace=0.14)
    gs_b = gridspec.GridSpec(3, 1, figure=fig, left=0.585, right=0.988, top=0.925, bottom=0.555,
                             height_ratios=[1.22, 0.96, 0.86], hspace=0.14)
    gs_c = gridspec.GridSpec(1, 1, figure=fig, left=0.068, right=0.495, top=0.430, bottom=0.075)
    gs_d = gridspec.GridSpec(1, 2, figure=fig, left=0.585, right=0.988, top=0.430, bottom=0.075, width_ratios=[1.02, 1.05], wspace=0.34)

    # =========================================================================
    # PANEL A: 12-mismatch frozen effective weights vs UV-melting ddG
    # =========================================================================
    ax_at = fig.add_subplot(gs_a[0, 0])
    ax_ad = fig.add_subplot(gs_a[0, 1])

    # Custom clean label offsets (dx, dy) in data units per pair so zero labels collide
    offsets_t = {
        "rG:dT": (0.20, -0.03),
        "rT:dG": (0.18, -0.042),
        "rA:dG": (0.18, 0.035),
        "rG:dG": (-0.16, -0.045),
        "rG:dA": (-0.18, 0.015),
        "rA:dC": (-0.18, -0.028),
        "rA:dA": (0.18, 0.032),
        "rC:dA": (0.18, 0.028),
        "rC:dT": (0.18, 0.025),
        "rT:dT": (-0.18, 0.022),
        "rT:dC": (-0.18, -0.028),
        "rC:dC": (0.18, -0.038),
    }
    offsets_d = {
        "rG:dT": (0.22, -0.045),
        "rT:dG": (0.20, -0.065),
        "rA:dC": (0.18, 0.045),
        "rG:dG": (-0.16, 0.06),
        "rA:dG": (-0.18, -0.045),
        "rG:dA": (0.18, -0.045),
        "rA:dA": (0.18, 0.048),
        "rT:dT": (-0.22, -0.06),
        "rC:dA": (0.18, 0.04),
        "rT:dC": (-0.18, -0.055),
        "rC:dT": (0.18, -0.045),
        "rC:dC": (0.18, -0.068),
    }

    for ax, key, title, accent, offs, ylims in [
        (ax_at, "target_anatomy", "Target frozen weights", PAL["target"], offsets_t, (-0.72, 0.05)),
        (ax_ad, "donor_anatomy", "Donor frozen weights", PAL["donor"], offsets_d, (-1.22, 0.02)),
    ]:
        fs.clean_ax(ax, grid="both")
        ax.set_title(title, fontsize=6.4, fontweight="bold", color=PAL["ink"], pad=3.0, loc="left")
        tbl = mech[key]["mm12_chemistry_table"]
        corrs = mech[key]["uv_melting_correlations"]
        rho_s = corrs["hero_w_eff_vs_neg_sugimoto2000"]["spearman_rho"]
        p_s = corrs["hero_w_eff_vs_neg_sugimoto2000"]["perm_p_10k"]
        rho_ws = corrs["hero_w_eff_vs_neg_watkins_sugimoto"]["spearman_rho"]
        p_ws = corrs["hero_w_eff_vs_neg_watkins_sugimoto"]["perm_p_10k"]

        xs_s, ys = [], []
        for row in tbl:
            pair = row["pair"]
            w = row["hero_w_eff_observed"]
            x_s = row["uv_sugimoto2000_penalty"]
            x_ws = row["uv_watkins_sugimoto_ddg"]
            col = pair_category_color(pair)
            xs_s.append(x_s)
            ys.append(w)

            # If Watkins homopair table shifts x, draw crisp horizontal connector + open triangle
            if abs(x_ws - x_s) > 0.05:
                ax.plot([x_s, x_ws], [w, w], color=col, lw=0.85, linestyle=":", alpha=0.8, zorder=2)
                ax.scatter([x_ws], [w], s=16, marker="^", color=PAL["white"], edgecolor=col, lw=0.85, zorder=4)

            ax.scatter([x_s], [w], s=26, marker="o", color=col, edgecolor=PAL["white"], lw=0.45, zorder=5)
            dx, dy = offs[pair]
            lbl = format_rna_dna_pair(pair)
            # Thin surface halo keeps pair labels legible where they cross the OLS trend
            # guide or a Watkins connector in the crowded purine-purine cluster.
            ax.text(x_s + dx, w + dy, lbl, fontsize=4.65,
                    fontweight="bold" if pair in ("rG:dT", "rT:dG", "rC:dC") else "normal",
                    color=PAL["ink"], ha="left" if dx >= 0 else "right", va="center", zorder=6,
                    path_effects=[pe.withStroke(linewidth=1.1, foreground=PAL["white"])])

        # OLS trend guide on Sugimoto (2000)
        z = np.polyfit(xs_s, ys, 1)
        xline = np.linspace(0.1, 3.5, 50)
        ax.plot(xline, np.polyval(z, xline), color=PAL["muted"], lw=0.8, linestyle="--", alpha=0.7, zorder=1)

        ax.set_xlim(-0.05, 6.25)
        ax.set_ylim(*ylims)
        ax.set_xticks([0, 1, 2, 3, 4, 5, 6])

        # Honest dual-reference correlation box
        p_s_str = "1.0 × 10⁻⁴" if p_s < 0.0002 else f"{p_s:.3f}"
        corr_txt = (
            f"Sug. (●): ρ = {rho_s:.3f}, p = {p_s_str}\n"
            f"Wat./Sug. (△): ρ = {rho_ws:.3f}, p = {p_ws:.3f}"
        )
        ax.text(
            0.97, 0.96, corr_txt, transform=ax.transAxes,
            fontsize=4.35, color=PAL["ink"], ha="right", va="top",
            bbox=dict(boxstyle="round,pad=0.18", fc=PAL["white"], ec=PAL["hairline"], lw=0.45, alpha=0.94),
        )
        if ax is ax_at:
            ax.set_ylabel("Frozen mismatch weight (η units)", fontsize=fs.AXIS_LABEL_FS)
            # Category mini-legend bottom-left
            h_cat = [
                ax.scatter([], [], s=15, color=PAL["hero_ext14"], label="Wobble"),
                ax.scatter([], [], s=15, color=PAL["hero"], label="Pur–Pur"),
                ax.scatter([], [], s=15, color=PAL["donor"], label="Pur–Pyr"),
                ax.scatter([], [], s=15, color=PAL["gbdt"], label="Pyr–Pyr"),
            ]
            ax.legend(handles=h_cat, loc="center right", bbox_to_anchor=(1.0, 0.36),
                      fontsize=4.55, handletextpad=0.18, borderaxespad=0.15, ncol=1)

    fig.text(0.289, 0.503, "Solution UV-melting mismatch penalty ΔΔG°₃₇ (kcal/mol)",
             fontsize=fs.AXIS_LABEL_FS - 0.1, color=PAL["ink"], ha="center", va="bottom")
    fs.panel_label(ax_at, "a", "Learned mismatch weights recover UV-melting chemistry", x_letter=-0.28, y_letter=1.10, x_sub=-0.04, y_sub=1.09)

    # =========================================================================
    # PANEL B: Verified PDB 8WT6/8WT7/8WT8 Cryo-EM contacts + p1-p11 profiles
    # =========================================================================
    ax_b_top = fig.add_subplot(gs_b[0, 0])
    ax_b_mid = fig.add_subplot(gs_b[1, 0])
    ax_b_bot = fig.add_subplot(gs_b[2, 0])

    # Top: Cryo-EM p1..p14 landmark ruler (STRICTLY corrected [M1-D1] coordinates!)
    ax_b_top.set_xlim(0.3, 14.7)
    ax_b_top.set_ylim(0.0, 11.4)
    ax_b_top.axis("off")

    # Domain colour bands along p1..p14
    bands = [
        (0.55, 5.45, PAL["tint_slate"], "LTG / LDG\np1–p5"),
        (5.55, 7.45, PAL["tint_sage"], "HSG\np6–p7"),
        (7.55, 9.45, PAL["tint_ochre"], "CT core\np8–p9"),
        (9.55, 11.45, PAL["tint_plum"], "RTG/RDG\np10–11"),
        (11.55, 14.45, PAL["neutral_band"], "Ext. arm\np12–14"),
    ]
    for x0, x1, fc, lbl in bands:
        rect = FancyBboxPatch(
            (x0, 0.30), x1 - x0, 2.75,
            boxstyle="round,pad=0.04,rounding_size=0.18",
            facecolor=fc, edgecolor="none", lw=0,
        )
        ax_b_top.add_patch(rect)
        ax_b_top.text((x0 + x1) / 2.0, 1.68, lbl, fontsize=4.45, fontweight="bold",
                      color=PAL["ink"], ha="center", va="center")

    # Exact [M1-D1] PDB: 8WT6/8WT7/8WT8 landmark callout pins — cleanly staggered on 2 non-overlapping tiers
    pins = [
        (1.0, 3.10, 0.45, 9.5, "Y264/M265/M268\nouter wedge (p1)", PAL["ink"], "left"),
        (4.0, 3.10, 4.0, 5.4, "TBL G53\nrG·dT (p4)", PAL["hero"], "center"),
        (6.5, 3.10, 5.55, 9.5, "HSG ratchet\nA81–U82 / G166–U167", PAL["hero_ext14"], "center"),
        (8.5, 3.10, 8.1, 5.4, "RuvC core\nG63/A61/N84", PAL["full14"], "center"),
        (9.5, 3.10, 9.7, 9.5, "Cleavage p9–10\nS241 + DEDD", PAL["fail"], "center"),
        (12.0, 3.10, 11.45, 5.4, "DBL G161\n(p12)", PAL["muted"], "center"),
        (12.5, 3.10, 14.55, 9.5, "DBL U159–160\nbulge (p12–13)", PAL["donor"], "right"),
        (14.0, 3.10, 14.62, 5.4, "Outer wedge\n(p14)", PAL["muted"], "right"),
    ]
    for xpin, y0, xtxt, ytxt, txt, col, ha in pins:
        ax_b_top.plot([xpin, xpin], [y0, ytxt - 1.1], color=col, lw=0.62, alpha=0.82)
        ax_b_top.scatter([xpin], [y0], s=8, color=col, zorder=5)
        ax_b_top.text(xtxt, ytxt, txt, fontsize=4.15, fontweight="bold",
                      color=PAL["ink"], ha=ha, va="center",
                      bbox=dict(boxstyle="round,pad=0.10", fc=PAL["white"], ec=col, lw=0.50, alpha=0.95))

    # Middle: Positional single-mismatch activity drop (p1-p7, p10-p11)
    fs.clean_ax(ax_b_mid, grid="y")
    t_pos = mech["target_anatomy"]["positional_zones_p1_p11"]
    d_pos = mech["donor_anatomy"]["positional_zones_p1_p11"]
    p_coords = np.array([r["pos_1based_11bp"] for r in t_pos])
    t_drop = np.array([r["mean_y_drop_vs_fam_mm0"] for r in t_pos])
    d_drop = np.array([r["mean_y_drop_vs_fam_mm0"] for r in d_pos])

    # Shade invariant CT core (p8-p9) and extended right arm (p12-p14)
    for ax_sub in (ax_b_mid, ax_b_bot):
        ax_sub.axvspan(7.55, 9.45, color=PAL["tint_ochre"], alpha=0.65, zorder=0)
        ax_sub.axvspan(11.55, 14.55, color=PAL["neutral_band"], alpha=0.75, zorder=0)

    # Plot left segment (p1..p7) and right segment (p10..p11) separately so line doesn't cross CT core
    left_mask = p_coords <= 7
    right_mask = p_coords >= 10
    for mask in (left_mask, right_mask):
        ax_b_mid.plot(p_coords[mask], t_drop[mask], "-o", color=PAL["target"], lw=1.25, ms=3.5,
                      markeredgecolor=PAL["white"], markeredgewidth=0.35, label="Target (TBL)" if mask[0] else None, zorder=4)
        ax_b_mid.plot(p_coords[mask], d_drop[mask], "-s", color=PAL["donor"], lw=1.25, ms=3.3,
                      markeredgecolor=PAL["white"], markeredgewidth=0.35, label="Donor (DBL)" if mask[0] else None, zorder=4)
    ax_b_mid.set_xlim(0.3, 14.7)
    ax_b_mid.set_ylim(-0.98, -0.58)
    ax_b_mid.set_yticks([-0.95, -0.80, -0.65])
    ax_b_mid.set_xticks(range(1, 15))
    ax_b_mid.set_xticklabels([])
    ax_b_mid.set_ylabel("Mismatch Δy", fontsize=fs.AXIS_LABEL_FS - 0.5)
    ax_b_mid.text(13.05, -0.78, "Unvaried in\n11-bp screen", fontsize=4.4, fontstyle="italic",
                  color=PAL["ink"], ha="center", va="center")
    ax_b_mid.legend(loc="lower left", fontsize=4.7, ncol=2, handletextpad=0.22, columnspacing=0.6, borderaxespad=0.1)

    # Bottom: Positional local unpairedness weight (diverging stems + dots, zero bar charts)
    fs.clean_ax(ax_b_bot, grid="y")
    t_punp = np.array([r["fold_punp_pos_weight"] for r in t_pos])
    d_punp = np.array([r["fold_punp_pos_weight"] for r in d_pos])
    ax_b_bot.axhline(0.0, color=PAL["ink"], lw=0.65, linestyle="--", zorder=2)
    for px, tv, dv in zip(p_coords, t_punp, d_punp):
        ax_b_bot.plot([px - 0.17, px - 0.17], [0.0, tv], color=PAL["target"], lw=1.45, alpha=0.85, zorder=3)
        ax_b_bot.plot([px + 0.17, px + 0.17], [0.0, dv], color=PAL["donor"], lw=1.45, alpha=0.85, zorder=3)
    ax_b_bot.scatter(p_coords - 0.17, t_punp, s=15, color=PAL["target"], edgecolor=PAL["white"], lw=0.35, zorder=5)
    ax_b_bot.scatter(p_coords + 0.17, d_punp, s=15, marker="s", color=PAL["donor"], edgecolor=PAL["white"], lw=0.35, zorder=5)
    ax_b_bot.annotate("Sign flip\nnear bulge", xy=(11.17, 0.022), xytext=(13.05, 0.014),
                      fontsize=4.4, fontweight="bold", color=PAL["ink"], ha="center", va="center",
                      arrowprops=dict(arrowstyle="->", color=PAL["donor"], lw=0.6))
    ax_b_bot.set_xlim(0.3, 14.7)
    ax_b_bot.set_ylim(-0.095, 0.035)
    ax_b_bot.set_yticks([-0.08, -0.04, 0.0, 0.02])
    ax_b_bot.set_xticks(range(1, 15))
    ax_b_bot.set_xticklabels([f"p{k}" for k in range(1, 15)], fontsize=4.85)
    ax_b_bot.set_ylabel("Unpaired wt.", fontsize=fs.AXIS_LABEL_FS - 0.5)
    ax_b_bot.set_xlabel("IS621 recognition position (PDB: 8WT6/8WT7/8WT8)", fontsize=fs.AXIS_LABEL_FS - 0.2)

    fs.panel_label(ax_b_top, "b", "Positional sensitivity mapped onto cryo-EM landmarks", x_letter=-0.16, y_letter=1.02, x_sub=-0.02, y_sub=1.01)

    # =========================================================================
    # PANEL C: Goldilocks 177-nt loop-unfolding decile curve & high-occlusion cliff
    # =========================================================================
    ax_c = fig.add_subplot(gs_c[0, 0])
    fs.clean_ax(ax_c, grid="both")

    t_dec = mech["target_anatomy"]["unfolding_dg_open_deciles_mm0"]
    d_dec = mech["donor_anatomy"]["unfolding_dg_open_deciles_mm0"]

    t_x = np.array([r["dg_open_mean"] for r in t_dec])
    t_yo = np.array([r["y_obs_mean"] for r in t_dec])
    t_yp = np.array([r["hero_mu_mean"] for r in t_dec])
    t_act = np.array([r["frac_above_1cpm"] for r in t_dec]) * 100.0

    d_x = np.array([r["dg_open_mean"] for r in d_dec])
    d_yo = np.array([r["y_obs_mean"] for r in d_dec])
    d_yp = np.array([r["hero_mu_mean"] for r in d_dec])
    d_act = np.array([r["frac_above_1cpm"] for r in d_dec]) * 100.0

    # Shaded optimum (~5-6.5 kcal/mol) and high-occlusion cliff (> 8 kcal/mol)
    ax_c.axvspan(5.0, 6.5, color=PAL["tint_sage"], alpha=0.80, zorder=0)
    ax_c.axvspan(8.0, 12.6, color=PAL["tint_fail"], alpha=0.65, zorder=0)
    ax_c.axvline(5.0, color=PAL["hero_ext14"], lw=0.65, linestyle=":", zorder=1)
    ax_c.axvline(8.0, color=PAL["fail"], lw=0.75, linestyle="--", zorder=1)

    ax_c.plot(t_x, t_yo, "-o", color=PAL["target"], lw=1.5, ms=4.2, markeredgecolor=PAL["white"], markeredgewidth=0.4,
              label="Target observed", zorder=5)
    ax_c.plot(t_x, t_yp, "--s", color=PAL["target"], lw=1.0, ms=3.0, markerfacecolor=PAL["white"], markeredgecolor=PAL["target"],
              alpha=0.85, label="Target predicted", zorder=4)

    ax_c.plot(d_x, d_yo, "-o", color=PAL["donor"], lw=1.5, ms=4.2, markeredgecolor=PAL["white"], markeredgewidth=0.4,
              label="Donor observed", zorder=5)
    ax_c.plot(d_x, d_yp, "--s", color=PAL["donor"], lw=1.0, ms=3.0, markerfacecolor=PAL["white"], markeredgecolor=PAL["donor"],
              alpha=0.85, label="Donor predicted", zorder=4)

    ax_c.text(5.75, 1.38, "Optimum\n5–6.5", fontsize=4.85, fontweight="bold", color=PAL["ink"], ha="center", va="top")
    ax_c.text(10.25, 1.38, "High-occlusion cliff\n(> 8 kcal/mol)", fontsize=4.85, fontweight="bold", color=PAL["ink"], ha="center", va="top")

    # Annotate Donor active fraction drop 75% -> 31% and Target peak -> cliff
    ax_c.annotate(
        f"Donor active: {d_act[0]:.0f}% → {d_act[-1]:.0f}%\nin top decile",
        xy=(d_x[-1], d_yo[-1]), xytext=(6.65, 0.54),
        fontsize=4.75, fontweight="bold", color=PAL["ink"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc=PAL["white"], ec=PAL["donor"], lw=0.55),
        arrowprops=dict(arrowstyle="->", color=PAL["donor"], lw=0.7),
    )
    ax_c.annotate(
        f"Target active:\n{t_act[5]:.0f}% → {t_act[-1]:.0f}%",
        xy=(t_x[-1], t_yo[-1]), xytext=(10.5, 1.03),
        fontsize=4.65, color=PAL["ink"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.15", fc=PAL["white"], ec=PAL["target"], lw=0.55),
        arrowprops=dict(arrowstyle="->", color=PAL["target"], lw=0.7),
    )

    ax_c.set_xlim(2.0, 12.5)
    ax_c.set_ylim(0.28, 1.44)
    ax_c.set_xlabel("Full-length 177-nt loop unfolding cost ΔG_open (kcal/mol)".replace("_open", "open"), fontsize=fs.AXIS_LABEL_FS)
    ax_c.set_xlabel("Full-length 177-nt loop unfolding cost ΔG (kcal/mol)", fontsize=fs.AXIS_LABEL_FS)
    ax_c.set_ylabel("Matched-guide mean log₁₀(CPM + 1)", fontsize=fs.AXIS_LABEL_FS)
    ax_c.legend(loc="lower left", ncol=2, fontsize=4.8, handletextpad=0.25, columnspacing=0.65, borderaxespad=0.18)
    fs.panel_label(ax_c, "c", "Nonlinear unfolding optimum and high-occlusion cliff", x_letter=-0.16, y_letter=1.08, x_sub=0.0, y_sub=1.07)

    # =========================================================================
    # PANEL D: Asymmetric cis cross-loop sequestration + Guo post-Csy4 split (slopegraphs)
    # =========================================================================
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    # d1: Paired slopegraph from Isolated domain (x=0) -> Full 177-nt (x=1)
    fs.clean_ax(ax_d1, grid="y")
    cis_t = mech["target_anatomy"]["cis_cross_loop_sequestration"]
    cis_d = mech["donor_anatomy"]["cis_cross_loop_sequestration"]

    t_iso, t_177 = cis_t["mean_dg_open_isolated"], cis_t["mean_dg_open_177nt"]
    d_iso, d_177 = cis_d["mean_dg_open_isolated"], cis_d["mean_dg_open_177nt"]

    ax_d1.plot([0.0, 1.0], [t_iso, t_177], "-o", color=PAL["target"], lw=1.8, ms=5.0,
               markeredgecolor=PAL["white"], markeredgewidth=0.55, zorder=4)
    ax_d1.plot([0.0, 1.0], [d_iso, d_177], "-s", color=PAL["donor"], lw=1.8, ms=4.8,
               markeredgecolor=PAL["white"], markeredgewidth=0.55, zorder=5)

    ax_d1.text(0.50, t_iso - 0.045,
               f"Target loop (nt 34–98)\n+0.00004 kcal/mol\n0.0% > 1 kcal  •  r = 0.9999999",
               ha="center", va="top", fontsize=4.35, color=PAL["ink"], fontweight="bold")
    ax_d1.text(0.50, d_177 + 0.042,
               f"Donor loop (nt 109–177)\n+{cis_d['mean_cis_cross_loop_penalty_kcal']:.3f} kcal/mol\n"
               f"{cis_d['frac_with_gt_1kcal_cis_penalty']*100:.1f}% > 1 kcal  •  r = {cis_d['corr_iso_vs_177']:.3f}",
               ha="center", va="bottom", fontsize=4.35, color=PAL["ink"], fontweight="bold")

    ax_d1.set_xticks([0.0, 1.0])
    ax_d1.set_xticklabels(["Isolated\ndomain", "Full\n177-nt"], fontsize=5.3)
    ax_d1.set_xlim(-0.28, 1.28)
    ax_d1.set_ylim(5.22, 6.24)
    ax_d1.set_yticks([5.3, 5.5, 5.7, 5.9, 6.1])
    ax_d1.set_ylabel("Mean unfolding cost ΔG (kcal/mol)", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_d1.set_title("177-nt vs isolated domain", fontsize=5.8, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")
    ax_d1.text(0.03, 0.96, "Bare RNA folding\n(pre-RNP loading)", transform=ax_d1.transAxes,
               fontsize=4.35, fontstyle="italic", color=PAL["ink"], ha="left", va="top")

    # d2: Guo et al. (2026) post-Csy4 split domain folding (paired cleavage trajectory)
    fs.clean_ax(ax_d2, grid="y")
    moesm6 = mech["guo2026_post_csy4_split_check"]["moesm6_folding_comparison"]
    moesm11 = mech["guo2026_post_csy4_split_check"]["moesm11_fig1i_stem_trim"]
    del2_fc = [r["mean_fold_change"] for r in moesm11 if r["variant"] == "Delete-2bp"][0]

    mfe_177 = [r["mfe"] for r in moesm6 if r["len"] == 177]
    mfe_280_rows = [r for r in moesm6 if r["len"] == 280]
    mfe_280 = [r["mfe"] for r in mfe_280_rows]
    mfe_111 = [r["post_csy4_left_mfe"] for r in mfe_280_rows]
    mfe_169 = [r["post_csy4_right_mfe"] for r in mfe_280_rows]

    cats = ["177-nt\ncore", "280-nt\npre-split", "111-nt\nTBL", "169-nt\nDBL"]
    cols_g = [PAL["slate"], PAL["gbdt"], PAL["target"], PAL["donor"]]
    xg = np.arange(len(cats))

    # Paired cleavage lines from each 280-nt precursor to its 111-nt TBL and 169-nt DBL domains
    for r in mfe_280_rows:
        y280 = -r["mfe"]
        y111 = -r["post_csy4_left_mfe"]
        y169 = -r["post_csy4_right_mfe"]
        ax_d2.plot([1.0, 2.0], [y280, y111], color=PAL["target"], lw=0.75, alpha=0.45, zorder=2)
        ax_d2.plot([1.0, 3.0], [y280, y169], color=PAL["donor"], lw=0.7, linestyle="--", alpha=0.40, zorder=2)

    for xi, vals, col in zip(xg, (mfe_177, mfe_280, mfe_111, mfe_169), cols_g):
        mval = -float(np.mean(vals))
        jitter = np.linspace(-0.09, 0.09, len(vals))
        ax_d2.scatter(xi + jitter, [-v for v in vals], s=13, color=PAL["white"], edgecolor=col, lw=0.75, zorder=4)
        ax_d2.plot([xi - 0.19, xi + 0.19], [mval, mval], color=col, lw=2.2, solid_capstyle="round", zorder=5)
        ax_d2.scatter([xi], [mval], s=26, marker="D", color=col, edgecolor=PAL["white"], lw=0.45, zorder=6)
        y_lbl_off = 5.5 if xi != 2 else -7.0
        va_lbl = "bottom" if xi != 2 else "top"
        ax_d2.text(xi, mval + y_lbl_off, f"{float(np.mean(vals)):.0f}",
                   ha="center", va=va_lbl, fontsize=4.7, fontweight="bold", color=PAL["ink"])

    ax_d2.annotate(
        f"Csy4 split relieves\nprecursor fold\n(Delete-2bp: {del2_fc:.2f}×)",
        xy=(2.35, 58), xytext=(2.58, 117),
        fontsize=4.45, fontweight="bold", color=PAL["ink"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc=PAL["white"], ec=PAL["hero_ext14"], lw=0.55),
        arrowprops=dict(arrowstyle="->", color=PAL["hero_ext14"], lw=0.65),
    )
    ax_d2.set_xticks(xg)
    ax_d2.set_xticklabels(cats, fontsize=4.75)
    ax_d2.set_xlim(-0.52, 3.55)
    ax_d2.set_ylim(22, 132)
    ax_d2.set_yticks([40, 60, 80, 100, 120])
    ax_d2.set_ylabel("Folding stability, −MFE (kcal/mol)", fontsize=fs.AXIS_LABEL_FS - 0.3)
    ax_d2.set_title("Post-Csy4 domain split", fontsize=5.8, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")

    fs.panel_label(ax_d1, "d", "Asymmetric cis sequestration and split domains", x_letter=-0.38, y_letter=1.10, x_sub=-0.04, y_sub=1.09)

    # Canonical §6.4 baked-in legend
    title = "Fig. 3 | Frozen ThermoSpan parameters recover UV-melting mismatch chemistry, cryo-EM contacts and asymmetric *cis* sequestration."
    overview = (
        "Dissecting the frozen ThermoSpan model without refitting corroborates that its learned parameters capture genuine molecular physics across "
        "mismatch thermodynamics, synaptic structural contacts, nonlinear loop-unfolding thresholds and cross-loop RNA folding."
    )
    panels = [
        (
            "a)",
            "Frozen effective linear mismatch weights across all 12 non-canonical RNA:DNA base pairs plotted against independent optical UV-melting "
            "penalties ΔΔG°₃₇ for Target (left) and Donor (right). Filled circles use Sugimoto (2000) values (Spearman *ρ* = 0.874 Target, 0.916 Donor; "
            "both permutation *p* = 1.0 × 10⁻⁴); dotted connectors to open triangles show Watkins (2011) homopair updates (*ρ* = 0.608 Target, *p* = 0.039; "
            "*ρ* = 0.636 Donor, *p* = 0.031), revealing where solution homopairs (rG·dG, rA·dA) shift inside protein-bound synaptic pockets. "
            "Partial mismatch weights separate both wobbles (rG·dT, rU·dG) above all 10 non-wobble lesions (*ρ* = 0.874/0.916), whereas full "
            "duplex-competition predictions resolve rG·dT >> rU·dG due to lower dA:dT versus dG:dC dsDNA opening cost."
        ),
        (
            "b)",
            "Positional single-mismatch activity drops (middle) and learned local unpairedness weights (bottom diverging stems) across positions 1–11 "
            "aligned to verified IS621 cryo-EM landmarks (top; PDB: 8WT6/8WT7/8WT8): distal transposase hydrophobic wedges (Y264, M265, M268) at outer "
            "duplex ends p1 and p14; native bridge RNA rG·dT wobble guide nucleotides TBL G53 (p4) and DBL G161 (p12, outside the 11-bp screen window); "
            "core-adjacent handshake-guide contacts (p6–p7: TBL A81–U82 and DBL G166–U167); RuvC dinucleotide-core readout (p8–p9: G63, A61, N84); "
            "composite RuvC–Tnp top-strand cleavage (S241 plus D11/E60/D102/D105 between p9 and p10); and the flipped-out DBL U159–U160 bulge "
            "between p12 and p13 (adjacent to p11 where right-arm unpairedness flips positive)."
        ),
        (
            "c)",
            "Matched-guide decile profiles across full-length 177-nt loop-unfolding cost showing a pronounced optimum near 5–6.5 kcal/mol (sage band) "
            "followed by a steep high-occlusion cliff above 8 kcal/mol (terracotta band; Donor active fraction above 1 CPM drops from 75% to 31% in the top decile), "
            "closely tracked by frozen ThermoSpan predictions (dashed curves)."
        ),
        (
            "d)",
            "Left: paired slopegraph of bare equilibrium ViennaRNA unfolding cost comparing isolated stem-loop domains to intact 177-nt transcripts "
            "(600 unique guides per screen, prior to *trans*-dimeric ribonucleoprotein assembly), revealing negligible *cis* interference in TBL "
            "(*r* = 0.9999999, 0% above 1 kcal/mol) versus asymmetric *cis* cross-loop sequestration in DBL (+0.215 kcal/mol mean, 5.8% above 1 kcal/mol, "
            "*r* = 0.916). Right: paired cleavage trajectories of Guo et al. (2026) engineered 280-nt precursors (−103 to −107 kcal/mol) cleaved by Csy4 "
            "into autonomous 111-nt and 169-nt domains (−37 to −41 and −54 to −58 kcal/mol; diamonds mark means), contextualising the 2.64-fold "
            "boost observed for optimal Delete-2bp stem trimming."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig3")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
