"""Generate Main Fig. 4: Partial cross-loop physical transfer (Target <-> Donor) and
mechanistic dissection of the matched-donor tree residual gap."""

from __future__ import annotations

import csv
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
    gs_b = gridspec.GridSpec(1, 2, figure=fig, left=0.515, right=0.715, top=0.885, bottom=0.095,
                             width_ratios=[2.6, 0.9], wspace=0.10)
    gs_c = gridspec.GridSpec(2, 1, figure=fig, left=0.795, right=0.980, top=0.885, bottom=0.095, height_ratios=[1.35, 0.85], hspace=0.45)

    # =========================================================================
    # PANEL A: Partial cross-loop physical transfer (paired directional slopegraphs)
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[1, 0])

    splits = ["Dev.", "Val.", "Test"]
    xs = np.arange(3)

    d2t_rho = [d2t_dev["zero_shot_spearman_all"], e6_val["d2t_zero_shot_rho"], e6_test["d2t_zero_shot_rho"]]
    t2d_rho = [t2d_dev["zero_shot_spearman_all"], e6_val["t2d_zero_shot_rho"], e6_test["t2d_zero_shot_rho"]]
    d2t_r2 = [d2t_dev["recal_1d_cv_r2_all"], e6_val["d2t_frozen_recal_r2"], e6_test["d2t_frozen_recal_r2"]]
    t2d_r2 = [t2d_dev["recal_1d_cv_r2_all"], e6_val["t2d_frozen_recal_r2"], e6_test["t2d_frozen_recal_r2"]]

    # Top: Zero-shot Spearman rank transfer trajectory with asymmetry ribbon
    fs.clean_ax(ax_a1, grid="y")
    ax_a1.fill_between(xs, t2d_rho, d2t_rho, color=PAL["hero_light"], alpha=0.18, zorder=1)
    ax_a1.plot(xs, d2t_rho, "-o", color=PAL["target"], lw=1.7, ms=4.8, markeredgecolor=PAL["white"], markeredgewidth=0.5,
               label="Donor → Target", zorder=4)
    ax_a1.plot(xs, t2d_rho, "-s", color=PAL["donor"], lw=1.7, ms=4.5, markeredgecolor=PAL["white"], markeredgewidth=0.5,
               label="Target → Donor", zorder=4)
    for i in range(3):
        ax_a1.text(xs[i], d2t_rho[i] + 0.032, f"{d2t_rho[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["ink"])
        ax_a1.text(xs[i], t2d_rho[i] - 0.038, f"{t2d_rho[i]:.2f}", ha="center", va="top", fontsize=4.8, fontweight="bold", color=PAL["ink"])

    # Overlay honest matched-only CV Spearman as open diamonds connected down from Dev.
    m_d2t = d2t_dev["zero_shot_spearman_mm0"]
    m_t2d = t2d_dev["zero_shot_spearman_mm0"]
    ax_a1.plot([-0.06, -0.06], [m_d2t, d2t_rho[0]], color=PAL["target"], lw=0.75, linestyle=":", alpha=0.7, zorder=2)
    ax_a1.plot([+0.06, +0.06], [m_t2d, t2d_rho[0]], color=PAL["donor"], lw=0.75, linestyle=":", alpha=0.7, zorder=2)
    ax_a1.scatter([-0.06], [m_d2t], s=20, marker="D", color=PAL["white"], edgecolor=PAL["target"], lw=0.95, zorder=5, label="Matched-only (Dev.)")
    ax_a1.scatter([+0.06], [m_t2d], s=20, marker="D", color=PAL["white"], edgecolor=PAL["donor"], lw=0.95, zorder=5)
    ax_a1.text(0.14, m_d2t + 0.01, f"{m_d2t:.2f}", fontsize=4.4, color=PAL["ink"], va="center", ha="left")
    ax_a1.text(0.14, m_t2d - 0.015, f"{m_t2d:.2f}", fontsize=4.4, color=PAL["ink"], va="center", ha="left")

    ax_a1.set_xticks(xs)
    ax_a1.set_xticklabels(splits, fontsize=5.6)
    ax_a1.set_xlim(-0.28, 2.28)
    ax_a1.set_ylim(0.05, 0.86)
    ax_a1.set_yticks([0.2, 0.4, 0.6, 0.8])
    ax_a1.set_ylabel("Zero-shot rank ρ", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a1.legend(loc="upper right", fontsize=4.55, handlelength=1.8, handletextpad=0.45, borderaxespad=0.12)

    # Bottom: Frozen 1D-spline recalibrated R^2 trajectory with asymmetry ribbon
    fs.clean_ax(ax_a2, grid="y")
    ax_a2.fill_between(xs, t2d_r2, d2t_r2, color=PAL["hero_light"], alpha=0.18, zorder=1)
    ax_a2.plot(xs, d2t_r2, "-o", color=PAL["target"], lw=1.7, ms=4.8, markeredgecolor=PAL["white"], markeredgewidth=0.5, zorder=4)
    ax_a2.plot(xs, t2d_r2, "-s", color=PAL["donor"], lw=1.7, ms=4.5, markeredgecolor=PAL["white"], markeredgewidth=0.5, zorder=4)
    for i in range(3):
        ax_a2.text(xs[i], d2t_r2[i] + 0.025, f"{d2t_r2[i]:.2f}", ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=PAL["ink"])
        ax_a2.text(xs[i], t2d_r2[i] - 0.028, f"{t2d_r2[i]:.2f}", ha="center", va="top", fontsize=4.8, fontweight="bold", color=PAL["ink"])
    ax_a2.text(
        1.0, 0.575, "Asymmetric transfer: canonical TBL vs bulged DBL",
        fontsize=4.5, fontstyle="italic", color=PAL["ink"], ha="center", va="top",
        bbox=dict(boxstyle="round,pad=0.15", fc=PAL["panel_bg"], ec="none", lw=0),
    )
    ax_a2.set_xticks(xs)
    ax_a2.set_xticklabels(splits, fontsize=5.6)
    ax_a2.set_xlim(-0.28, 2.28)
    ax_a2.set_ylim(0.05, 0.61)
    ax_a2.set_yticks([0.15, 0.30, 0.45])
    ax_a2.set_ylabel("Recalibrated R²", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a2.set_xlabel("Evaluation partition", fontsize=fs.AXIS_LABEL_FS - 0.1)

    fs.panel_label(ax_a1, "a", "Partial cross-loop physical transfer", x_letter=-0.25, y_letter=1.13, x_sub=-0.04, y_sub=1.12)

    # =========================================================================
    # PANEL B: Top-10 GBDT permutation-importance drivers (split-scale Cleveland dot plot)
    # =========================================================================
    # A single linear 0-0.45 axis renders the eight tail drivers (0.021-0.060) as an
    # unreadable stack, so the axis is broken into a resolved tail segment and a narrow
    # segment carrying the lone dominant driver. Both segments stay linear and zero-true.
    ax_b = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])
    fs.clean_ax(ax_b, grid="x")
    fs.clean_ax(ax_b2, grid="x")

    top10 = anat["top_15_gbdt_perm_importance_mm0"][:10]
    yb = np.arange(len(top10))[::-1].astype(float)
    BREAK_LO, BREAK_HI = 0.105, 0.325
    for yi, row in zip(yb, top10):
        fk = row["feature"]
        imp = row["perm_imp_mean"]
        sd = row["perm_imp_std"]
        col = FEATURE_CAT_COLOR.get(fk, PAL["slate"])
        host = ax_b2 if imp > BREAK_LO else ax_b
        # Dotted row leader (not a stem to zero) keeps long labels tied to their dot
        ax_b.plot([0.0, BREAK_LO], [yi, yi], color=PAL["light_grey"], lw=0.45,
                  linestyle=(0, (1.0, 1.6)), zorder=1)
        if host is ax_b2:
            ax_b2.plot([BREAK_HI, imp], [yi, yi], color=PAL["light_grey"], lw=0.45,
                       linestyle=(0, (1.0, 1.6)), zorder=1)
        host.errorbar(imp, yi, xerr=sd, fmt="none", ecolor=PAL["ink"], elinewidth=0.75, capsize=1.5, zorder=4)
        host.scatter([imp], [yi], s=32 if yi >= 8 else 24, color=col, edgecolor=PAL["white"], lw=0.5, zorder=5)
        # Flip the value label inboard when the dot sits near the right edge of its segment
        seg_hi = 0.395 if host is ax_b2 else BREAK_LO
        if imp + sd + 0.028 > seg_hi:
            host.text(imp - sd - 0.004, yi, f"{imp:.3f}", va="center", ha="right",
                      fontsize=4.75, fontweight="bold" if yi >= 8 else "normal",
                      color=PAL["ink"])
        else:
            host.text(imp + sd + 0.004, yi, f"{imp:.3f}", va="center", ha="left",
                      fontsize=4.75, fontweight="bold" if yi >= 8 else "normal",
                      color=PAL["ink"])

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([PLAIN_FEATURE_LABELS.get(r["feature"], r["feature"]) for r in top10], fontsize=5.25)
    ax_b.set_xlim(0.0, BREAK_LO)
    ax_b.set_ylim(-0.65, 9.65)
    ax_b.set_xticks([0.0, 0.05, 0.10])
    ax_b.set_xticklabels(["0", "0.05", "0.10"])

    ax_b2.set_yticks([])
    ax_b2.spines["left"].set_visible(False)
    ax_b2.patch.set_visible(False)  # let the panel-wide callout show through the break
    ax_b2.set_xlim(BREAK_HI, 0.395)
    ax_b2.set_ylim(-0.65, 9.65)
    ax_b2.set_xticks([0.35])
    ax_b2.set_xticklabels(["0.35"])

    # Axis-break marks on the two facing edges
    for ax_brk, xpos in ((ax_b, 1.0), (ax_b2, 0.0)):
        ax_brk.plot([xpos, xpos], [0.0, 0.030], transform=ax_brk.transAxes, clip_on=False,
                    color=PAL["white"], lw=2.2, zorder=9)
        for dx in (-0.016, 0.016):
            ax_brk.plot([xpos + dx - 0.022, xpos + dx + 0.022], [0.004, 0.028],
                        transform=ax_brk.transAxes, clip_on=False,
                        color=PAL["ink"], lw=0.55, zorder=10)
    ax_b.text(1.14, -0.085, "Tree permutation importance (ΔR²), split scale",
              transform=ax_b.transAxes, fontsize=fs.AXIS_LABEL_FS - 0.15,
              color=PAL["ink"], ha="center", va="top")

    # Honest training vs held-out gap callout in open bottom-right space
    t_test_gbdt = audit3["screens"]["donor"]["GBDT_Seq72_Plus_BiophysCtrl"]["r2_mm0"]
    t_test_hero = audit3["screens"]["donor"]["Hero_v02"]["r2_mm0"]
    # Kept to two lines so it fits the empty row gap; full wording lives in the legend
    train_box = (
        f"Trees vs ThermoSpan — dev. fit R² {anat['r2_gbdt_train_dev']:.3f} vs {anat['r2_hero_train_dev']:.3f};\n"
        f"held-out test R² {t_test_gbdt:.3f} vs {t_test_hero:.3f} (+{t_test_gbdt - t_test_hero:.3f})"
    )
    ax_b.text(
        1.10, 0.112, train_box, transform=ax_b.transAxes,
        fontsize=4.3, color=PAL["ink"], ha="right", va="center", multialignment="left",
        bbox=dict(boxstyle="round,pad=0.22", fc=PAL["white"], ec=PAL["gbdt"], lw=0.55, alpha=0.96),
        zorder=8,
    )
    fs.panel_label(ax_b, "b", "Donor matched-guide tree drivers", x_letter=-1.31, y_letter=1.055, x_sub=-0.92, y_sub=1.048)

    # =========================================================================
    # PANEL C: Strand-specific RNA homopolymer residual strip + bulk zero-residual check
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[1, 0])

    corr_map = anat["ctrl_and_poly_residual_correlations"]

    # Load per-oligo matched donor residuals (y - fullfit_Hero_v02) joined by id
    poly_resids: dict[str, np.ndarray] = {}
    oof_path = fs.RESULTS_DIR / "donor_dev_v02_oof.tsv"
    bio_path = fs.SCRATCH_DIR / "processed" / "donor_dev_biophys.tsv"
    if oof_path.exists() and bio_path.exists():
        oof_map = {}
        with open(oof_path, "r", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                oof_map[row["id"]] = (int(row["mm"]), float(row["y"]) - float(row["fullfit_Hero_v02"]))
        raw_lists = {k: [] for k in ("ctrl_polyA4", "ctrl_polyT4", "ctrl_polyC4", "ctrl_polyG4")}
        with open(bio_path, "r", newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                mm_val, res_val = oof_map[row["id"]]
                if mm_val == 0:
                    for k in raw_lists:
                        if float(row[k]) > 0.5:
                            raw_lists[k].append(res_val)
        for k, vals in raw_lists.items():
            arr = np.asarray(vals, dtype=np.float64)
            assert abs(float(np.mean(arr)) - corr_map[k]["mean_hero_resid_when_1"]) < 1e-4
            poly_resids[k] = arr

    # Top: Per-oligo residual distribution strip + Mean ± 95% CI
    fs.clean_ax(ax_c1, grid="x")
    poly_items = [
        ("LDG rA4\n(n = 52)", "ctrl_polyA4", corr_map["ctrl_polyA4"], PAL["fail"]),
        ("LDG rU4\n(n = 13)", "ctrl_polyT4", corr_map["ctrl_polyT4"], PAL["gbdt"]),
        ("LDG rG4\n(n = 41)", "ctrl_polyG4", corr_map["ctrl_polyG4"], PAL["slate"]),
        ("LDG rC4\n(n = 73)", "ctrl_polyC4", corr_map["ctrl_polyC4"], PAL["hero_ext14"]),
    ]
    yp = np.arange(len(poly_items))[::-1].astype(float)
    ax_c1.axvline(0.0, color=PAL["ink"], lw=0.75, linestyle="--", zorder=2)
    rng = np.random.default_rng(2026)

    for yi, (lbl, k, d, col) in zip(yp, poly_items):
        mval = d["mean_hero_resid_when_1"]
        if k in poly_resids:
            pts = poly_resids[k]
            jit = rng.uniform(-0.18, 0.18, size=len(pts))
            ax_c1.scatter(pts, np.full(len(pts), yi) + jit, s=6.5, color=col, alpha=0.35, edgecolors="none", zorder=2)
            ci95 = 1.96 * float(np.std(pts, ddof=1)) / np.sqrt(len(pts))
            ax_c1.errorbar(mval, yi, xerr=ci95, fmt="none", ecolor=PAL["ink"], elinewidth=1.45, capsize=2.0, zorder=4)
        ax_c1.scatter([mval], [yi], s=32, marker="D", color=col, edgecolor=PAL["white"], lw=0.6, zorder=5)
        sign = "+" if mval >= 0 else ""
        ax_c1.text(mval, yi + 0.27, f"{sign}{mval:.3f}", ha="center", va="bottom", fontsize=4.65,
                   fontweight="bold" if k in ("ctrl_polyA4", "ctrl_polyC4") else "normal", color=PAL["ink"],
                   bbox=dict(boxstyle="square,pad=0.04", fc=PAL["white"], ec="none", alpha=0.86), zorder=6)

    ax_c1.set_yticks(yp)
    ax_c1.set_yticklabels([x[0] for x in poly_items], fontsize=5.1)
    ax_c1.set_xlim(-2.45, 1.75)
    ax_c1.set_ylim(-0.55, 3.78)
    ax_c1.set_xticks([-2, -1, 0, 1])
    ax_c1.set_xlabel("Residual (obs. − pred.)", fontsize=fs.AXIS_LABEL_FS - 0.25)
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
    ax_c2.set_title("Bulk physics exhausted", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=2.5, loc="left")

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
            "frozen test partitions in both directions (slate-blue circles, Donor trained and evaluated on Target; plum squares, Target trained and "
            "evaluated on Donor; shaded ribbon shows directional asymmetry). Top: zero-shot Spearman rank correlation (*ρ* = 0.55–0.58 Donor → Target "
            "versus 0.42–0.46 Target → Donor across all strata; open diamonds show modest within-matched-guide development rank correlation, "
            "*ρ* = 0.20 and 0.14). Bottom: development-frozen one-dimensional spline recalibrated *R*² (0.37–0.41 Donor → Target versus 0.16–0.24 "
            "Target → Donor), reflecting directional pocket asymmetry between the canonical target-binding loop and the bulged donor-binding loop."
        ),
        (
            "b)",
            "Split-scale Cleveland dot plot of the top ten 5-repeat permutation-importance drivers (mean ± s.d.) of the 455-feature gradient-boosted "
            "tree model predicting matched-donor development-set activity directly. Local structural-sequence interactions dominate—led by cytosine "
            "at donor handshake-guide position 7 (DBL p7 = C, 0.358; reflecting strong cytosine depletion, ThermoSpan donor p7 DNA cytosine weight "
            "−0.285 and pre-strand-exchange G166·dC7 locking) and core-flanking unpairedness (0.093). Callout notes that high development training "
            "explained variance (0.862 trees versus 0.729 ThermoSpan) translates into only a +0.033 held-out test margin (0.768 versus 0.734)."
        ),
        (
            "c)",
            "Top: per-oligo strand-specific ThermoSpan residual distributions (dots, individual oligos; diamonds with error bars, mean ± 95% CI) on "
            "matched donor guides harbouring four-nucleotide RNA homopolymer tracts inside the donor-binding loop, separating four-adenosine RNA tracts "
            "(LDG rA4, *n* = 52, mean residual −0.268) cleanly from four-uridine tracts (LDG rU4, *n* = 13, −0.173), four-guanosine tracts "
            "(LDG rG4, *n* = 41, −0.107) and four-cytosine tracts (LDG rC4, *n* = 73, +0.180). Bottom: Pearson correlations with matched-donor "
            "ThermoSpan residuals confirm that bulk unfolding energy (*r* = +0.003), RNA:DNA duplex energy (*r* = +0.016) and GC content "
            "(*r* = −0.009) are already exhausted."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig4")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
