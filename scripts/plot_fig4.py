"""Generate Main Fig. 4: Partial cross-loop physical transfer (Target <-> Donor) and
mechanistic dissection of the matched-donor tree residual gap."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


PLAIN_FEATURE_LABELS = {
    "seq_loop_g6_C": "DBL p7 = C (HSG base)",
    "fold_punp_core": "Core-flanking unpairedness",
    "seq_dna_g0_T": "LDG p1 DNA = T",
    "seq_dna_g10_C": "RDG p11 DNA = C",
    "seq_dna_g2_T": "LDG p3 DNA = T",
    "seq_dna_g9_G": "RDG p10 DNA = G",
    "fold_efe": "177-nt ensemble free energy",
    "rloop_ddg_right": "Right-arm net ΔΔG",
    "seq_dna_g2_A": "LDG p3 DNA = A",
    "seq_dna_g6_T": "HSG p7 DNA = T",
    "rloop_dinuc_TT": "Duplex TT dinucleotide",
    "seq_loop_g0_T": "LDG p1 loop = U",
}

FEATURE_CAT_COLOR = {
    "seq_loop_g6_C": PAL["donor"],
    "fold_punp_core": PAL["hero_ext14"],
    "fold_efe": PAL["hero_ext14"],
    "rloop_ddg_right": PAL["hero"],
}


def main() -> None:
    v02 = json.loads((fs.RESULTS_DIR / "v02_biophys_summary.json").read_text())
    audit2 = json.loads((fs.RESULTS_DIR / "audit2_val_dev_confirmatory.json").read_text())
    audit3 = json.loads((fs.RESULTS_DIR / "audit3_vault_final_confirmatory.json").read_text())
    mech = json.loads((fs.RESULTS_DIR / "m02_p1_mechanistic_anatomy.json").read_text())

    # Cross-loop invariant metrics across Dev, Val, Test
    cl_dev = {r["train_screen"]: r for r in v02["cross_loop_invariant"]}
    t2d_dev = cl_dev["Target_DEV"]
    d2t_dev = cl_dev["Donor_DEV"]
    e6_val = audit2["endpoints"]["E6_cross_loop_invariant"]
    e6_test = audit3["endpoints"]["E6_cross_loop_invariant"]

    anat = mech["donor_mm0_gbdt_anatomy"]

    fig = fs.make_figure(plot_height_mm=118.0)

    # 3-column asymmetric orchestration:
    # Panel a (left, 2 stacked or side-by-side transfer sub-axes) | Panel b (center, top-10 permutation importance) | Panel c (right, homopolymer residuals + bulk zero-residual check)
    gs_a = gridspec.GridSpec(2, 1, figure=fig, left=0.068, right=0.325, top=0.885, bottom=0.095, hspace=0.40)
    gs_b = gridspec.GridSpec(1, 1, figure=fig, left=0.515, right=0.715, top=0.885, bottom=0.095)
    gs_c = gridspec.GridSpec(2, 1, figure=fig, left=0.805, right=0.985, top=0.885, bottom=0.095, height_ratios=[1.35, 0.85], hspace=0.45)

    # =========================================================================
    # PANEL A: Partial cross-loop physical transfer (57 position-agnostic features)
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[1, 0])

    splits = ["Dev.", "Val.", "Test"]
    xs = np.arange(3)
    w = 0.34

    d2t_rho = [d2t_dev["zero_shot_spearman_all"], e6_val["d2t_zero_shot_rho"], e6_test["d2t_zero_shot_rho"]]
    t2d_rho = [t2d_dev["zero_shot_spearman_all"], e6_val["t2d_zero_shot_rho"], e6_test["t2d_zero_shot_rho"]]
    d2t_r2 = [d2t_dev["recal_1d_cv_r2_all"], e6_val["d2t_frozen_recal_r2"], e6_test["d2t_frozen_recal_r2"]]
    t2d_r2 = [t2d_dev["recal_1d_cv_r2_all"], e6_val["t2d_frozen_recal_r2"], e6_test["t2d_frozen_recal_r2"]]

    # Top: Zero-shot Spearman rank transfer
    fs.clean_ax(ax_a1, grid="y")
    ax_a1.bar(xs - w / 2, d2t_rho, width=w, color=PAL["target"], alpha=0.85, edgecolor=PAL["ink"], lw=0.45, label="Donor → Target")
    ax_a1.bar(xs + w / 2, t2d_rho, width=w, color=PAL["donor"], alpha=0.85, edgecolor=PAL["ink"], lw=0.45, label="Target → Donor")
    for i in range(3):
        ax_a1.text(xs[i] - w / 2, d2t_rho[i] + 0.02, f"{d2t_rho[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["target"])
        ax_a1.text(xs[i] + w / 2, t2d_rho[i] + 0.02, f"{t2d_rho[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["donor"])
    # Overlay honest matched-only CV Spearman as open diamonds on Dev
    ax_a1.scatter([0 - w / 2], [d2t_dev["zero_shot_spearman_mm0"]], s=18, marker="D", color=PAL["white"],
                  edgecolor=PAL["target"], lw=0.9, zorder=5, label="Matched-only (Dev.)")
    ax_a1.scatter([0 + w / 2], [t2d_dev["zero_shot_spearman_mm0"]], s=18, marker="D", color=PAL["white"],
                  edgecolor=PAL["donor"], lw=0.9, zorder=5)
    ax_a1.set_xticks(xs)
    ax_a1.set_xticklabels(splits, fontsize=5.6)
    ax_a1.set_ylim(0.0, 0.86)
    ax_a1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax_a1.set_ylabel("Zero-shot rank ρ", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a1.legend(loc="upper right", fontsize=4.6, handlelength=1.0, handletextpad=0.3, borderaxespad=0.12)

    # Bottom: Frozen 1D-spline recalibrated R^2
    fs.clean_ax(ax_a2, grid="y")
    ax_a2.bar(xs - w / 2, d2t_r2, width=w, color=PAL["target"], alpha=0.85, edgecolor=PAL["ink"], lw=0.45)
    ax_a2.bar(xs + w / 2, t2d_r2, width=w, color=PAL["donor"], alpha=0.85, edgecolor=PAL["ink"], lw=0.45)
    for i in range(3):
        ax_a2.text(xs[i] - w / 2, d2t_r2[i] + 0.015, f"{d2t_r2[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["target"])
        ax_a2.text(xs[i] + w / 2, t2d_r2[i] + 0.015, f"{t2d_r2[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["donor"])
    ax_a2.text(
        1.0, 0.575, "Asymmetric transfer: canonical TBL vs bulged DBL",
        fontsize=4.5, fontstyle="italic", color=PAL["muted"], ha="center", va="top",
        bbox=dict(boxstyle="round,pad=0.15", fc="#F8FAFC", ec=PAL["light_grey"], lw=0.4),
    )
    ax_a2.set_xticks(xs)
    ax_a2.set_xticklabels(splits, fontsize=5.6)
    ax_a2.set_ylim(0.0, 0.61)
    ax_a2.set_yticks([0.0, 0.15, 0.30, 0.45])
    ax_a2.set_ylabel("Recalibrated R²", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a2.set_xlabel("Evaluation partition", fontsize=fs.AXIS_LABEL_FS - 0.1)

    fs.panel_label(ax_a1, "a", "Partial cross-loop physical transfer", x_letter=-0.25, y_letter=1.13, x_sub=-0.04, y_sub=1.12)

    # =========================================================================
    # PANEL B: Top-10 GBDT permutation-importance drivers on Donor matched guides
    # =========================================================================
    ax_b = fig.add_subplot(gs_b[0, 0])
    fs.clean_ax(ax_b, grid="x")

    top10 = anat["top_15_gbdt_perm_importance_mm0"][:10]
    yb = np.arange(len(top10))[::-1].astype(float)
    for yi, row in zip(yb, top10):
        fk = row["feature"]
        imp = row["perm_imp_mean"]
        sd = row["perm_imp_std"]
        col = FEATURE_CAT_COLOR.get(fk, PAL["slate"])
        ax_b.barh(yi, imp, height=0.64, color=col, alpha=0.86 if yi >= 7 else 0.65,
                  edgecolor=PAL["ink"], lw=0.38, zorder=3)
        ax_b.errorbar(imp, yi, xerr=sd, fmt="none", ecolor=PAL["ink"], elinewidth=0.75, capsize=1.6, zorder=4)
        ax_b.text(imp + sd + 0.008, yi, f"{imp:.3f}", va="center", ha="left",
                  fontsize=4.75, fontweight="bold" if yi >= 8 else "normal",
                  color=col if yi >= 8 else PAL["ink"])

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([PLAIN_FEATURE_LABELS.get(r["feature"], r["feature"]) for r in top10], fontsize=5.25)
    ax_b.set_xlim(0.0, 0.445)
    ax_b.set_ylim(-0.65, 9.65)
    ax_b.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4])
    ax_b.set_xlabel("Tree permutation importance (ΔR²)", fontsize=fs.AXIS_LABEL_FS - 0.15)

    # Honest training vs held-out gap callout in open bottom-right space
    t_test_gbdt = audit3["screens"]["donor"]["GBDT_Seq72_Plus_BiophysCtrl"]["r2_mm0"]
    t_test_hero = audit3["screens"]["donor"]["Hero_v02"]["r2_mm0"]
    train_box = (
        f"Training fit (dev. set):\n"
        f"  Trees R² = {anat['r2_gbdt_train_dev']:.3f}\n"
        f"  Biophys. R² = {anat['r2_hero_train_dev']:.3f}\n"
        f"Held-out test gap:\n"
        f"  {t_test_gbdt:.3f} vs {t_test_hero:.3f} (+{t_test_gbdt - t_test_hero:.3f})"
    )
    ax_b.text(
        0.97, 0.04, train_box, transform=ax_b.transAxes,
        fontsize=4.55, color=PAL["ink"], ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec=PAL["gbdt"], lw=0.5, alpha=0.95),
    )
    fs.panel_label(ax_b, "b", "Donor matched-guide tree drivers", x_letter=-0.88, y_letter=1.055, x_sub=-0.62, y_sub=1.048)

    # =========================================================================
    # PANEL C: Strand-specific RNA homopolymer residuals + bulk zero-residual check
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[1, 0])

    corr_map = anat["ctrl_and_poly_residual_correlations"]

    # Top: Diverging bar chart of 4-nt RNA homopolymer mean biophysical residuals
    fs.clean_ax(ax_c1, grid="x")
    poly_items = [
        ("LDG rA4\n(n = 52)", corr_map["ctrl_polyA4"], PAL["fail"]),
        ("LDG rU4\n(n = 13)", corr_map["ctrl_polyT4"], PAL["gbdt"]),
        ("LDG rG4\n(n = 41)", corr_map["ctrl_polyG4"], PAL["slate"]),
        ("LDG rC4\n(n = 73)", corr_map["ctrl_polyC4"], PAL["hero_ext14"]),
    ]
    yp = np.arange(len(poly_items))[::-1].astype(float)
    ax_c1.axvline(0.0, color=PAL["ink"], lw=0.75, zorder=2)
    for yi, (lbl, d, col) in zip(yp, poly_items):
        mval = d["mean_hero_resid_when_1"]
        ax_c1.barh(yi, mval, height=0.60, color=col, alpha=0.86, edgecolor=PAL["ink"], lw=0.4, zorder=3)
        if mval < 0:
            ax_c1.text(mval - 0.015, yi, f"{mval:.3f}", ha="right", va="center", fontsize=4.75,
                       fontweight="bold" if "rA4" in lbl else "normal", color=col)
        else:
            ax_c1.text(mval + 0.015, yi, f"+{mval:.3f}", ha="left", va="center", fontsize=4.75,
                       fontweight="bold", color=col)
    ax_c1.set_yticks(yp)
    ax_c1.set_yticklabels([x[0] for x in poly_items], fontsize=5.1)
    ax_c1.set_xlim(-0.48, 0.38)
    ax_c1.set_ylim(-0.55, 3.6)
    ax_c1.set_xticks([-0.3, 0.0, 0.3])
    ax_c1.set_xlabel("Mean biophysical residual", fontsize=fs.AXIS_LABEL_FS - 0.25)
    ax_c1.set_title("Loop RNA 4-nt homopolymers", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=2.5, loc="left")

    # Bottom: Residual Pearson r comparison (homopolymers vs exhausted bulk biophysics)
    fs.clean_ax(ax_c2, grid="x")
    r_items = [
        ("LDG rA4", corr_map["ctrl_polyA4"]["r_with_hero_resid"], PAL["fail"]),
        ("LDG rC4", corr_map["ctrl_polyC4"]["r_with_hero_resid"], PAL["hero_ext14"]),
        ("RNA:DNA ΔG", corr_map["rloop_dg_rnadna_tot"]["r_with_hero_resid"], PAL["muted"]),
        ("Unfolding ΔG", corr_map["fold_dg_open_both"]["r_with_hero_resid"], PAL["muted"]),
        ("GC content", corr_map["ctrl_gc_all9"]["r_with_hero_resid"], PAL["muted"]),
    ]
    yr = np.arange(len(r_items))[::-1].astype(float)
    ax_c2.axvline(0.0, color=PAL["ink"], lw=0.7, zorder=2)
    for yi, (lbl, rv, col) in zip(yr, r_items):
        ax_c2.plot([0.0, rv], [yi, yi], color=col, lw=1.35, zorder=3)
        ax_c2.scatter([rv], [yi], s=18, color=col, edgecolor=PAL["white"], lw=0.35, zorder=5)
    ax_c2.set_yticks(yr)
    ax_c2.set_yticklabels([x[0] for x in r_items], fontsize=4.95)
    ax_c2.set_xlim(-0.085, 0.085)
    ax_c2.set_ylim(-0.6, 4.6)
    ax_c2.set_xticks([-0.06, 0.0, 0.06])
    ax_c2.set_xlabel("Residual correlation (r)", fontsize=fs.AXIS_LABEL_FS - 0.25)
    ax_c2.set_title("Bulk physics exhausted", fontsize=5.6, fontstyle="italic", color=PAL["muted"], pad=2.5, loc="left")

    fs.panel_label(ax_c1, "c", "Strand-specific homopolymer gap", x_letter=-0.46, y_letter=1.14, x_sub=-0.26, y_sub=1.13)

    # Canonical §6.4 baked-in legend
    title = "Fig. 4 | Partial cross-loop physical transfer and mechanistic dissection of the matched-donor residual gap."
    overview = (
        "Position-agnostic thermodynamic features transfer substantially between opposite bridge loops without refitting, while "
        "residual dissection isolates the exact local handshake-guide and strand-specific homopolymer features driving the small "
        "gradient-boosted tree advantage on matched donor guides."
    )
    panels = [
        (
            "a)",
            "Partial cross-loop physical transfer using 57 position-agnostic thermodynamic features across development, frozen validation and "
            "frozen test partitions in both directions (blue, Donor trained and evaluated on Target; purple, Target trained and evaluated on Donor). "
            "Top: zero-shot Spearman rank correlation (*ρ* = 0.55–0.58 Donor → Target versus 0.42–0.46 Target → Donor across all strata; open diamonds "
            "show modest within-matched-guide development rank correlation, *ρ* = 0.20 and 0.14). Bottom: development-frozen one-dimensional spline "
            "recalibrated *R*² (0.37–0.41 Donor → Target versus 0.16–0.24 Target → Donor), reflecting directional pocket asymmetry between the canonical "
            "target-binding loop and the bulged donor-binding loop."
        ),
        (
            "b)",
            "Top ten permutation-importance drivers (mean ± s.d.) explaining the matched-donor development-set residual of 455-feature gradient-boosted "
            "trees over the biophysical model. Local structural-sequence interactions dominate—led by cytosine at donor handshake-guide position 7 "
            "(DBL p7 = C, 0.358) and core-flanking unpairedness (0.093). Callout notes that high development training explained variance (0.862 trees "
            "versus 0.729 biophysical) translates into only a +0.033 held-out test margin (0.768 versus 0.734)."
        ),
        (
            "c)",
            "Top: strand-specific mean biophysical residuals on matched donor guides harbouring four-nucleotide RNA homopolymer tracts inside the "
            "donor-binding loop, separating four-adenosine RNA tracts (LDG rA4, *n* = 52, mean residual −0.268) cleanly from four-uridine tracts "
            "(LDG rU4, *n* = 13, −0.173), four-guanosine tracts (LDG rG4, *n* = 41, −0.107) and four-cytosine tracts (LDG rC4, *n* = 73, +0.180). "
            "Bottom: Pearson correlations with matched-donor biophysical residuals confirm that bulk unfolding energy (*r* = +0.003), RNA:DNA duplex "
            "energy (*r* = +0.016) and GC content (*r* = −0.009) are already exhausted."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig4")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
