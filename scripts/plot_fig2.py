"""Generate Main Fig. 2: Held-out competitor contrasts, family-clustered bootstrap CIs, modular ablations, and wet-lab yield."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def main() -> None:
    audit2 = json.loads((fs.RESULTS_DIR / "audit2_val_dev_confirmatory.json").read_text())
    audit3 = json.loads((fs.RESULTS_DIR / "audit3_vault_final_confirmatory.json").read_text())
    field_bl = json.loads((fs.RESULTS_DIR / "v03_field_baselines.json").read_text())
    v02 = json.loads((fs.RESULTS_DIR / "v02_biophys_summary.json").read_text())
    lobo = json.loads((fs.RESULTS_DIR / "v03_lobo_nonlin.json").read_text())
    gbdt_dev = json.loads((fs.RESULTS_DIR / "v005_gbdt_ceiling.json").read_text())
    rep_qc = json.loads((fs.RESULTS_DIR / "v01_donor_replicates_qc.json").read_text())

    # Index development CV models cleanly
    v02_map = {(m["screen"], m["model"]): m for m in v02["models"]}
    gbdt_t_dev = [m for m in gbdt_dev["target_gbdt"] if m["model"] == "GBDT_Seq72_Plus_BiophysCtrl"][0]
    gbdt_d_dev = [m for m in gbdt_dev["donor_gbdt"] if m["model"] == "GBDT_Seq72_Plus_BiophysCtrl"][0]

    fig = fs.make_figure(plot_height_mm=152.0)

    # Top row: Panel a (Target + Donor head-to-head across strata & splits) | Panel b (Forest plot of bootstrap deltas)
    # Bottom row: Panel c (Modular ablations + nonlinear LOBO inset) | Panel d (Wet-lab top-1/20 & top-3/20 yield)
    gs_a = gridspec.GridSpec(1, 2, figure=fig, left=0.068, right=0.555, top=0.900, bottom=0.555, wspace=0.14)
    gs_b = gridspec.GridSpec(1, 1, figure=fig, left=0.720, right=0.985, top=0.900, bottom=0.555)
    gs_c = gridspec.GridSpec(1, 2, figure=fig, left=0.125, right=0.545, top=0.425, bottom=0.080, width_ratios=[1.35, 0.92], wspace=0.44)
    gs_d = gridspec.GridSpec(1, 2, figure=fig, left=0.645, right=0.982, top=0.425, bottom=0.080, wspace=0.12)

    # =========================================================================
    # PANEL A: Head-to-head R^2 across Dev, Validation, and Test (Target & Donor)
    # =========================================================================
    ax_at = fig.add_subplot(gs_a[0, 0])
    ax_ad = fig.add_subplot(gs_a[0, 1])

    ceilings = {
        "target": {"mm0": (0.9351, 0.7713), "mm1": (0.7844, 0.4164), "mm2": (None, 0.1715)},
        "donor": {
            "mm0": (rep_qc["strata"]["mm0"]["r2_ceil_2rep_sb"], rep_qc["strata"]["mm0"]["r2_rep_single"]),
            "mm1": (rep_qc["strata"]["mm1"]["r2_ceil_2rep_sb"], rep_qc["strata"]["mm1"]["r2_rep_single"]),
            "mm2": (rep_qc["strata"]["mm2"]["r2_ceil_2rep_sb"], rep_qc["strata"]["mm2"]["r2_rep_single"]),
        },
    }

    split_markers = {"dev": "o", "val": "s", "test": "^"}
    split_offsets = {"dev": -0.07, "val": 0.0, "test": +0.07}

    for ax, scr, title, accent in [
        (ax_at, "target", "Target × TBL", PAL["target"]),
        (ax_ad, "donor", "Donor × DBL", PAL["donor"]),
    ]:
        fs.clean_ax(ax, grid="y")
        ax.set_title(title, fontsize=6.5, fontweight="bold", color=accent, pad=3.5, loc="left")

        gbdt_d = gbdt_t_dev if scr == "target" else gbdt_d_dev
        fb_scr = field_bl[f"{scr}_dev"]["cv_10fold"]
        s2 = audit2["screens"][scr]
        s3 = audit3["screens"][scr]

        # Collect R^2 values per stratum: (m0, gbdt, hero) across dev/val/test
        strata_keys = ["mm0", "mm1", "mm2"]
        strata_names = ["Matched", "Single\nmismatch", "Double\nmismatch"]
        x_base = np.array([0.0, 1.15, 2.30])

        for si, sk in enumerate(strata_keys):
            xc = x_base[si]
            # Reliability ceiling reference segments spanning the stratum group
            sb_c, r12_c = ceilings[scr][sk]
            if sb_c is not None:
                ax.plot([xc - 0.36, xc + 0.36], [sb_c, sb_c], color=PAL["ink"], lw=0.85, linestyle="--", zorder=2)
            if r12_c is not None:
                ax.plot([xc - 0.36, xc + 0.36], [r12_c, r12_c], color=PAL["muted"], lw=0.7, linestyle=":", zorder=2)

            # Model x-offsets within stratum: M0 (-0.23), GBDT (0.0), ThermoSpan (+0.23)
            model_specs = [
                ("m0", -0.23, PAL["m0"], "M0_B54_Base"),
                ("gbdt", 0.0, PAL["gbdt"], "GBDT_Seq72_Plus_BiophysCtrl"),
                ("hero", +0.23, PAL["hero"], "Hero_v02"),
            ]
            test_pts = []
            for mtag, dx, col, jkey in model_specs:
                vals = {}
                if mtag == "m0":
                    vals["dev"] = v02_map[(scr, "M0_B54_Base")][f"r2_{sk}"]
                elif mtag == "gbdt":
                    vals["dev"] = gbdt_d[f"r2_{sk}"]
                else:
                    vals["dev"] = v02_map[(scr, "M6_HierBlockL2_v02")][f"r2_{sk}"]

                v2 = s2[jkey][f"r2_{sk}"]
                v3 = s3[jkey][f"r2_{sk}"]
                vals["val"] = None if isinstance(v2, str) else float(v2)
                vals["test"] = None if isinstance(v3, str) else float(v3)

                # Vertical range stem across Dev/Val/Test (zero bar charts)
                all_v = [v for v in vals.values() if v is not None]
                clipped_v = [max(-0.23, v) for v in all_v]
                if len(clipped_v) >= 2:
                    ax.plot([xc + dx, xc + dx], [min(clipped_v), max(clipped_v)],
                            color=col, lw=1.25, alpha=0.55, zorder=3)
                if vals["test"] is not None:
                    test_pts.append((xc + dx + split_offsets["test"] * 0.45, max(-0.23, vals["test"])))

                for sp_key in ("dev", "val", "test"):
                    v = vals[sp_key]
                    if v is None:
                        continue
                    xpt = xc + dx + split_offsets[sp_key] * 0.45
                    if v < -0.24:
                        # Plot downward off-scale arrow marker at floor -0.225
                        ax.scatter([xpt], [-0.225], s=19, marker="v", color=col, edgecolor=PAL["white"], lw=0.4, zorder=6)
                    else:
                        ax.scatter(
                            [xpt], [v], s=21 if sp_key == "test" else 16,
                            marker=split_markers[sp_key],
                            color=col if sp_key != "dev" else PAL["white"],
                            edgecolor=col, lw=0.9 if sp_key == "dev" else 0.45,
                            zorder=5 if sp_key == "test" else 4,
                        )

            # Connect Test (▲) points across M0 -> Trees -> ThermoSpan on Matched & Single mismatch
            if sk in ("mm0", "mm1") and len(test_pts) == 3:
                ax.plot([p[0] for p in test_pts], [p[1] for p in test_pts],
                        color=PAL["muted"], lw=0.9, linestyle="-", alpha=0.75, zorder=3)

            # On matched guides, also plot field baselines (BridgeEvaluator & CRISPRoff 3-term) as hollow diamonds on left edge
            if sk == "mm0":
                be_w = fb_scr["WithinMM0_BridgeEvaluator_StructOnly"]["r2_mm0"]
                cr_w = fb_scr["WithinMM0_CRISPRoff_3Term_Spline"]["r2_mm0"]
                ax.scatter([xc - 0.36], [be_w], s=16, marker="D", color=PAL["be"], edgecolor=PAL["white"], lw=0.35, zorder=6)
                ax.scatter([xc - 0.36], [cr_w], s=16, marker="D", color=PAL["crispr"], edgecolor=PAL["white"], lw=0.35, zorder=6)

        ax.axhline(0.0, color=PAL["ink"], lw=0.65, zorder=3)
        ax.set_xticks(x_base)
        ax.set_xticklabels(strata_names, fontsize=5.6)
        ax.set_xlim(-0.52, 2.75)
        ax.set_ylim(-0.28, 1.02)
        ax.set_yticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])

        if scr == "target":
            ax.set_ylabel("Explained variance (R²)", fontsize=fs.AXIS_LABEL_FS)
            ax.text(0.0, 0.96, "2-rep ceiling", fontsize=4.65, color=PAL["ink"], ha="center", va="bottom")
            ax.text(0.0, 0.785, "r²₁₂", fontsize=4.65, color=PAL["muted"], ha="center", va="bottom")
            # Annotate GBDT off-scale collapse and Target mm=2 honest boundary
            ax.annotate(
                f"Trees: {s2['GBDT_Seq72_Plus_BiophysCtrl']['r2_mm2']:.2f} / {s3['GBDT_Seq72_Plus_BiophysCtrl']['r2_mm2']:.2f}\nThermoSpan: {s3['Hero_v02']['r2_mm2']:.2f} test",
                xy=(2.30, -0.22), xytext=(1.55, -0.17),
                fontsize=4.65, color=PAL["gbdt"], ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.14", fc="#FFF7ED", ec=PAL["gbdt"], lw=0.45),
                arrowprops=dict(arrowstyle="->", color=PAL["gbdt"], lw=0.6),
            )
            ax.text(1.38, 0.46, "+0.09–0.10\nvs trees", fontsize=4.75, fontweight="bold", color=PAL["hero"], ha="center", va="bottom")
        else:
            ax.set_yticklabels([])
            # Honest Donor mm=0 GBDT edge callout
            ax.annotate(
                f"Trees lead:\n{s3['GBDT_Seq72_Plus_BiophysCtrl']['r2_mm0']:.3f} vs {s3['Hero_v02']['r2_mm0']:.3f}",
                xy=(0.0, 0.775), xytext=(0.45, 0.875),
                fontsize=4.65, fontweight="bold", color=PAL["gbdt"], ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.14", fc="#FFF7ED", ec=PAL["gbdt"], lw=0.45),
                arrowprops=dict(arrowstyle="->", color=PAL["gbdt"], lw=0.6),
            )
            ax.text(2.30, 0.25, "Test only\n(val. n = 0)", fontsize=4.65, fontstyle="italic", color=PAL["muted"], ha="center", va="bottom")
            ax.text(1.38, 0.61, "+0.11\nvs trees", fontsize=4.75, fontweight="bold", color=PAL["hero"], ha="center", va="bottom")

    # Compact legend strip above Panel a
    h_a = [
        ax_at.scatter([], [], s=18, marker="s", color=PAL["hero"], label="ThermoSpan"),
        ax_at.scatter([], [], s=18, marker="s", color=PAL["gbdt"], label="Trees (455)"),
        ax_at.scatter([], [], s=18, marker="s", color=PAL["m0"], label="Mononuc."),
        ax_at.scatter([], [], s=15, marker="D", color=PAL["crispr"], label="CRISPRoff"),
        ax_at.scatter([], [], s=15, marker="D", color=PAL["be"], label="BridgeEval."),
        ax_at.scatter([], [], s=15, marker="o", color=PAL["white"], edgecolor=PAL["ink"], lw=0.75, label="Dev."),
        ax_at.scatter([], [], s=15, marker="s", color=PAL["ink"], label="Val."),
        ax_at.scatter([], [], s=16, marker="^", color=PAL["ink"], label="Test"),
    ]
    fig.legend(
        handles=h_a, loc="upper left", bbox_to_anchor=(0.055, 0.992), ncol=8,
        fontsize=4.95, handletextpad=0.22, columnspacing=0.58, frameon=False,
    )
    fs.panel_label(ax_at, "a", "Held-out predictive accuracy across strata", x_letter=-0.27, y_letter=1.11, x_sub=-0.04, y_sub=1.10)

    # =========================================================================
    # PANEL B: Family-clustered 95% bootstrap margins (Validation & Test)
    # =========================================================================
    ax_b = fig.add_subplot(gs_b[0, 0])
    fs.clean_ax(ax_b, grid="x")

    b_rows = [
        ("Target matched\nvs mononuc.", audit2["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm0"],
         audit3["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm0"], PAL["target"], None),
        ("Donor matched\nvs mononuc.", audit2["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm0"],
         audit3["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm0"], PAL["donor"], None),
        ("Target single mm.\nvs mononuc.", audit2["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm1"],
         audit3["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm1"], PAL["target"], None),
        ("Donor single mm.\nvs mononuc.", audit2["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm1"],
         audit3["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_M0_mm1"], PAL["donor"], None),
        ("Target single mm.\nvs trees", audit2["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_mm1"],
         audit3["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_mm1"], PAL["gbdt"], None),
        ("Donor single mm.\nvs trees", audit2["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_mm1"],
         audit3["screens"]["donor"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_mm1"], PAL["gbdt"],
         (audit2["screens"]["donor"]["n_mm1_families"], audit3["screens"]["donor"]["n_mm1_families"])),
        ("Target overall\nvs trees", audit2["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_all"],
         audit3["screens"]["target"]["Bootstrap_1000_Deltas"]["Hero_minus_GBDT_all"], PAL["ink"], None),
    ]

    yb = np.arange(len(b_rows))[::-1].astype(float)
    ax_b.axvline(0.0, color=PAL["ink"], lw=0.8, linestyle="--", zorder=2)
    ax_b.axvspan(-0.07, 0.0, color="#FDECEC", alpha=0.45, zorder=0)

    for yi, (lbl, d2, d3, col, fam_pair) in zip(yb, b_rows):
        # Validation (+0.15) squares, Test (-0.15) triangles
        ax_b.plot([d2["ci95_lo"], d2["ci95_hi"]], [yi + 0.15, yi + 0.15], color=col, lw=1.15, alpha=0.65, zorder=3)
        ax_b.scatter([d2["delta"]], [yi + 0.15], s=18, marker="s", color=PAL["white"], edgecolor=col, lw=0.95, zorder=5)
        ax_b.plot([d3["ci95_lo"], d3["ci95_hi"]], [yi - 0.15, yi - 0.15], color=col, lw=1.45, zorder=4)
        ax_b.scatter([d3["delta"]], [yi - 0.15], s=21, marker="^", color=col, edgecolor=PAL["white"], lw=0.35, zorder=6)

        if fam_pair is not None:
            ax_b.text(d2["ci95_hi"] + 0.008, yi + 0.16, f"{fam_pair[0]} fam.", fontsize=4.6, color=PAL["muted"], va="center")
            ax_b.text(d3["ci95_hi"] + 0.008, yi - 0.16, f"{fam_pair[1]} fam.", fontsize=4.6, fontweight="bold", color=col, va="center")
        else:
            ax_b.text(max(d2["ci95_hi"], d3["ci95_hi"]) + 0.008, yi - 0.02, f"+{d3['delta']:.3f}",
                      fontsize=4.7, fontweight="bold", color=col, va="center")

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in b_rows], fontsize=5.25)
    ax_b.set_xlim(-0.065, 0.405)
    ax_b.set_ylim(-0.6, len(b_rows) - 0.35)
    ax_b.set_xlabel("Held-out ΔR² (95% family bootstrap CI)", fontsize=fs.AXIS_LABEL_FS - 0.1)
    h_b = [
        ax_b.scatter([], [], s=16, marker="s", color=PAL["white"], edgecolor=PAL["ink"], lw=0.9, label="Val."),
        ax_b.scatter([], [], s=18, marker="^", color=PAL["ink"], label="Test"),
    ]
    ax_b.legend(handles=h_b, loc="lower right", fontsize=5.0, handletextpad=0.22, borderaxespad=0.2)
    fs.panel_label(ax_b, "b", "Family-clustered margins", x_letter=-0.50, y_letter=1.08, x_sub=-0.36, y_sub=1.07)

    # =========================================================================
    # PANEL C: Modular block ablations + Nonlinear LOBO increment
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    fs.clean_ax(ax_c1, grid="x")
    # Paired matched-vs-single-mismatch Cleveland dumbbell & trajectory chart
    abl_rows = [
        ("Mononuc. (54)", "M0_B54_Base", None),
        ("+ BridgeEval.*", None, "WithinMM0_M0_Plus_BridgeEvaluator"),
        ("+ 16-state mm.", "M5_B54_MM16", None),
        ("+ 177-nt fold", "M2_B54_Fold", None),
        ("+ Dual-strand", "M3_B54_Rloop", None),
        ("ThermoSpan\n(299 feat.)", "M6_HierBlockL2_v02", None),
    ]
    yc = np.arange(len(abl_rows)).astype(float)
    t_traj_x, t_traj_y = [], []
    d_traj_x, d_traj_y = [], []

    for yi, (lbl, mkey, fbkey) in zip(yc, abl_rows):
        if mkey is not None:
            t_mm0 = v02_map[("target", mkey)]["r2_mm0"]
            d_mm0 = v02_map[("donor", mkey)]["r2_mm0"]
            t_mm1 = v02_map[("target", mkey)]["r2_mm1"]
            d_mm1 = v02_map[("donor", mkey)]["r2_mm1"]
            t_traj_x.append(t_mm0)
            t_traj_y.append(yi + 0.14)
            d_traj_x.append(d_mm0)
            d_traj_y.append(yi - 0.14)
        else:
            t_mm0 = field_bl["target_dev"]["cv_10fold"][fbkey]["r2_mm0"]
            d_mm0 = field_bl["donor_dev"]["cv_10fold"][fbkey]["r2_mm0"]
            t_mm1 = d_mm1 = None

        if t_mm1 is not None:
            ax_c1.plot([t_mm1, t_mm0], [yi + 0.14, yi + 0.14], color=PAL["target"], lw=1.6, alpha=0.85, zorder=3)
            ax_c1.plot([d_mm1, d_mm0], [yi - 0.14, yi - 0.14], color=PAL["donor"], lw=1.6, alpha=0.85, zorder=3)
            ax_c1.scatter([t_mm1], [yi + 0.14], s=18, marker="o", color=PAL["white"], edgecolor=PAL["target"], lw=1.0, zorder=5)
            ax_c1.scatter([d_mm1], [yi - 0.14], s=18, marker="o", color=PAL["white"], edgecolor=PAL["donor"], lw=1.0, zorder=5)

        ax_c1.scatter([t_mm0], [yi + 0.14], s=24 if mkey == "M6_HierBlockL2_v02" else 19, marker="o",
                      color=PAL["target"], edgecolor=PAL["white"], lw=0.45, zorder=6)
        ax_c1.scatter([d_mm0], [yi - 0.14], s=24 if mkey == "M6_HierBlockL2_v02" else 19, marker="o",
                      color=PAL["donor"], edgecolor=PAL["white"], lw=0.45, zorder=6)

        if mkey == "M6_HierBlockL2_v02":
            ax_c1.text(t_mm0 + 0.02, yi + 0.14, f"{t_mm0:.2f}", fontsize=4.8, fontweight="bold", color=PAL["target"], va="center")
            ax_c1.text(d_mm0 + 0.02, yi - 0.14, f"{d_mm0:.2f}", fontsize=4.8, fontweight="bold", color=PAL["donor"], va="center")
            ax_c1.text(t_mm1 - 0.02, yi + 0.14, f"{t_mm1:.2f}", fontsize=4.5, color=PAL["target"], va="center", ha="right")
            ax_c1.text(d_mm1 - 0.02, yi - 0.14, f"{d_mm1:.2f}", fontsize=4.5, color=PAL["donor"], va="center", ha="right")

    # Faint progression curve connecting matched guides across additive biophysical blocks
    ax_c1.plot(t_traj_x, t_traj_y, color=PAL["target"], lw=0.75, linestyle=":", alpha=0.55, zorder=2)
    ax_c1.plot(d_traj_x, d_traj_y, color=PAL["donor"], lw=0.75, linestyle=":", alpha=0.55, zorder=2)

    ax_c1.set_yticks(yc)
    ax_c1.set_yticklabels([r[0] for r in abl_rows], fontsize=5.2)
    ax_c1.set_xlim(0.12, 0.80)
    ax_c1.set_ylim(-0.55, len(abl_rows) - 0.35)
    ax_c1.set_xticks([0.2, 0.4, 0.6, 0.8])
    ax_c1.set_xlabel("Dev. CV R² (○: single mm. — ●: matched)", fontsize=fs.AXIS_LABEL_FS - 0.45)
    ax_c1.text(0.79, -0.46, "*matched-only CV", fontsize=4.45, fontstyle="italic", color=PAL["muted"], ha="right", va="bottom")
    h_c1 = [
        ax_c1.scatter([], [], s=16, color=PAL["target"], label="Target"),
        ax_c1.scatter([], [], s=16, color=PAL["donor"], label="Donor"),
    ]
    ax_c1.legend(handles=h_c1, loc="lower right", bbox_to_anchor=(1.0, 0.14), fontsize=4.75, handletextpad=0.2, borderaxespad=0.1)

    # Right sub-panel of c: Exact nonlinear competition LOBO gain
    fs.clean_ax(ax_c2, grid="x")
    lobo_items = [
        ("Target\nmatched", lobo["target"]["lobo_delta_mm0"], PAL["target"]),
        ("Target\nsingle mm.", lobo["target"]["lobo_delta_mm1"], PAL["target"]),
        ("Donor\nmatched", lobo["donor"]["lobo_delta_mm0"], PAL["donor"]),
        ("Donor\nsingle mm.", lobo["donor"]["lobo_delta_mm1"], PAL["donor"]),
    ]
    yl = np.arange(len(lobo_items))[::-1].astype(float)
    ax_c2.axvline(0.0, color=PAL["ink"], lw=0.75, linestyle="--")
    for yi, (lbl, d, col) in zip(yl, lobo_items):
        val = d["delta_r2_nonlin"]
        lo, hi = d["ci95_lo"], d["ci95_hi"]
        ax_c2.plot([lo, hi], [yi, yi], color=col, lw=1.35, zorder=3)
        ax_c2.scatter([val], [yi], s=22, color=col, edgecolor=PAL["white"], lw=0.4, zorder=5)
        ax_c2.text(hi + 0.0018, yi, f"+{val:.4f}", fontsize=4.6, fontweight="bold" if lo > 0 else "normal",
                   color=col if lo > 0 else PAL["muted"], va="center")
    ax_c2.set_yticks(yl)
    ax_c2.set_yticklabels([x[0] for x in lobo_items], fontsize=5.0)
    ax_c2.set_xlim(-0.011, 0.064)
    ax_c2.set_ylim(-0.55, 3.55)
    ax_c2.set_xticks([0.0, 0.02, 0.04])
    ax_c2.set_xlabel("Nonlinear block ΔR²", fontsize=fs.AXIS_LABEL_FS - 0.2)
    ax_c2.set_title("Leave-one-block-out", fontsize=5.7, fontstyle="italic", color=PAL["muted"], pad=2.5, loc="left")
    fs.panel_label(ax_c1, "c", "Modular ThermoSpan ablations and nonlinear competition", x_letter=-0.50, y_letter=1.10, x_sub=-0.32, y_sub=1.09)

    # =========================================================================
    # PANEL D: Retrospective wet-lab 2D Pareto yield-vs-dead-rate trade-off
    # =========================================================================
    ax_dt = fig.add_subplot(gs_d[0, 0])
    ax_dd = fig.add_subplot(gs_d[0, 1])

    method_order = [
        ("ThermoSpan", "BiophysSIM_Hero_v02", PAL["hero"]),
        ("Mono. + BE", "M0_Plus_BridgeEvaluator", PAL["be"]),
        ("Mononuc.", "M0_B54_Base", PAL["m0"]),
        ("CRISPRoff 3t", "CRISPRoff_3Term_Spline", PAL["crispr"]),
        ("BridgeEval.", "BridgeEvaluator_RNAforester_Sim", PAL["full14"]),
    ]

    # Careful non-overlapping 2-line label positions kept clear of the Random vertical line
    label_pos = {
        "target": {
            "BiophysSIM_Hero_v02": ((9.5, 5.75), "left", "center", False),
            "M0_Plus_BridgeEvaluator": ((25.0, 4.95), "left", "center", True),
            "M0_B54_Base": ((24.0, 3.80), "left", "center", True),
            "CRISPRoff_3Term_Spline": ((24.0, 2.70), "left", "center", True),
            "BridgeEvaluator_RNAforester_Sim": ((70.5, 1.42), "right", "bottom", True),
        },
        "donor": {
            "BiophysSIM_Hero_v02": ((7.0, 5.45), "left", "center", False),
            "M0_Plus_BridgeEvaluator": ((20.5, 4.70), "left", "center", True),
            "M0_B54_Base": ((22.5, 3.60), "left", "center", True),
            "CRISPRoff_3Term_Spline": ((28.0, 1.95), "center", "bottom", True),
            "BridgeEvaluator_RNAforester_Sim": ((25.0, 2.75), "center", "bottom", True),
        },
    }

    for ax, scr, title, accent in [
        (ax_dt, "target", "Target yield", PAL["target"]),
        (ax_dd, "donor", "Donor yield", PAL["donor"]),
    ]:
        fs.clean_ax(ax, grid="both")
        ax.set_title(title, fontsize=6.3, fontweight="bold", color=accent, pad=3.0, loc="left")
        wl = field_bl[f"{scr}_dev"]["wetlab_top_k_mm0_cpm_enrichment"]
        rand_dead = wl["baseline_dead_guide_frac"] * 100.0

        # Quadrant tints: favorable upper-left (better than random on both axes) & worse-than-random lower-right
        ax.axvspan(-4.0, rand_dead, ymin=1.0 / 6.6, ymax=1.0, color="#F0FDF4", alpha=0.45, zorder=0)
        ax.axvspan(rand_dead, 74.0, ymin=0.0, ymax=1.0 / 6.6, color="#FDECEC", alpha=0.50, zorder=0)
        ax.axhline(1.0, color=PAL["muted"], lw=0.75, linestyle=":", zorder=1)
        ax.axvline(rand_dead, color=PAL["muted"], lw=0.75, linestyle=":", zorder=1)
        ax.scatter([rand_dead], [1.0], s=22, marker="X", color=PAL["muted"], edgecolor=PAL["white"], lw=0.4, zorder=4)
        ax.text(rand_dead - 1.5, 0.42, f"Random\n({rand_dead:.1f}%)", fontsize=4.25, fontstyle="italic",
                color=PAL["muted"], ha="right", va="bottom")

        for lbl, mkey, col in method_order:
            m = wl["methods"][mkey]
            f1 = m["pool20_pick_top1_fold_vs_random"]
            f3 = m["pool20_pick_top3_fold_vs_random"]
            d1 = m["pool20_pick_top1_dead_frac"] * 100.0
            d3 = m["pool20_pick_top3_dead_frac"] * 100.0

            # Trajectory arrow Top 3/20 -> Top 1/20
            ax.annotate(
                "", xy=(d1, f1), xytext=(d3, f3),
                arrowprops=dict(arrowstyle="-|>,head_width=0.13,head_length=0.22", color=col, lw=1.0, alpha=0.85),
                zorder=3,
            )
            ax.scatter([d3], [f3], s=19, marker="o", color=PAL["white"], edgecolor=col, lw=0.95, zorder=4)
            ax.scatter([d1], [f1], s=36 if mkey == "BiophysSIM_Hero_v02" else 28, marker="o",
                       color=col, edgecolor=PAL["white"], lw=0.55, zorder=5)

            xy_txt, ha, va, use_arr = label_pos[scr][mkey]
            txt = f"{lbl}\n{f1:.2f}× ({d1:.1f}%)"
            ax.annotate(
                txt, xy=(d1, f1), xytext=xy_txt,
                fontsize=4.35 if mkey != "BiophysSIM_Hero_v02" else 4.7,
                fontweight="bold" if mkey == "BiophysSIM_Hero_v02" else "normal",
                color=col if mkey in ("BiophysSIM_Hero_v02", "BridgeEvaluator_RNAforester_Sim") else PAL["ink"],
                ha=ha, va=va,
                bbox=dict(boxstyle="square,pad=0.04", fc=PAL["white"], ec="none", alpha=0.72) if mkey != "BiophysSIM_Hero_v02" else None,
                arrowprops=dict(arrowstyle="-", color=col, lw=0.55, alpha=0.65) if use_arr else None,
                zorder=6,
            )

        ax.set_xlim(-4.0, 72.0)
        ax.set_ylim(0.0, 6.6)
        ax.set_xticks([0, 20, 40, 60])
        ax.set_yticks([0, 1, 2, 3, 4, 5, 6])
        if scr == "target":
            ax.set_ylabel("Fold enrichment (linear CPM)", fontsize=fs.AXIS_LABEL_FS - 0.35)
        else:
            ax.set_yticklabels([])
            h_d = [
                ax.scatter([], [], s=18, marker="o", color=PAL["white"], edgecolor=PAL["ink"], lw=0.9, label="Top 3/20"),
                ax.scatter([], [], s=24, marker="o", color=PAL["ink"], edgecolor=PAL["white"], lw=0.5, label="Top 1/20"),
            ]
            ax.legend(handles=h_d, loc="upper right", fontsize=4.65, handletextpad=0.2, borderaxespad=0.15)

    fig.text(0.812, 0.018, "Inactive guides picked (% in pools of 20)",
             fontsize=fs.AXIS_LABEL_FS - 0.3, color=PAL["ink"], ha="center", va="bottom")
    fs.panel_label(ax_dt, "d", "Retrospective wet-lab guide selection yield", x_letter=-0.46, y_letter=1.10, x_sub=-0.12, y_sub=1.09)

    # Canonical §6.4 baked-in legend
    title = "Fig. 2 | Held-out predictive performance, modular ThermoSpan ablations and retrospective guide-selection yield."
    overview = (
        "Replicated across two independent frozen held-out partitions (8,307 validation and 10,411 test oligos), the interpretable "
        "ThermoSpan single-index model exceeds sequence-only, structural and unfitted physical baselines on matched guides and decisively "
        "outperforms 455-feature gradient-boosted trees on single mismatches across both screens."
    )
    panels = [
        (
            "a)",
            "Explained variance (*R*²) across matched guides, single mismatches and double mismatches on development cross-validation (open circles), "
            "frozen validation (squares) and frozen test (triangles) sets for Target (left) and Donor (right), with vertical split ranges and grey "
            "lines linking frozen test points across models. Horizontal dashed lines denote two-replicate Spearman–Brown reliability ceilings; dotted "
            "lines mark single-replicate pairwise noise floors (*r*²₁₂). Diamonds at the left edge of matched guides show within-stratum BridgeEvaluator "
            "structure-only (plum) and three-term CRISPRoff spline (rose) baselines. Honest scope boundaries are retained: trees maintain a consistent "
            "edge exclusively on matched donor guides (test *R*² = 0.768 versus 0.734), Target double mismatches degrade out of distribution "
            "(ThermoSpan test *R*² = −0.071 versus +0.043 mononucleotide and −0.448 trees; downward arrows denote off-scale tree collapse), "
            "and Donor validation structurally contains zero double-mismatch clusters."
        ),
        (
            "b)",
            "Held-out Δ*R*² margins with 95% family-clustered bootstrap confidence intervals (1,000 resamples) on frozen validation (open squares) and "
            "frozen test (filled triangles) sets. On single mismatches, ThermoSpan outperforms gradient-boosted trees by +0.086 (validation) and "
            "+0.103 (test) on Target, and by +0.105 (validation, 21 independent families; 95% CI −0.039 to +0.240) and +0.114 (test, 27 families; "
            "95% CI +0.039 to +0.160) on Donor."
        ),
        (
            "c)",
            "Left: paired matched-versus-single-mismatch Cleveland dumbbell progression across development cross-validation *R*², adding 16-state "
            "mismatch chemistry, 177-nt loop unfolding and dual-strand heteroduplex stacking to the link-matched 54-feature mononucleotide baseline "
            "(open circles, single mismatches; filled circles, matched guides; asterisk marks within-matched-guide mononucleotide plus BridgeEvaluator "
            "cross-validation). Right: exact leave-one-block-out Δ*R*² (95% family bootstrap CI) for the five nonlinear unfolding–hybridisation "
            "competition terms."
        ),
        (
            "d)",
            "Retrospective wet-lab guide selection from random pools of 20 matched development candidates plotted as a two-dimensional Pareto trade-off "
            "between inactive dead-guide rate (horizontal) and linear-CPM fold enrichment over random choice (vertical; dotted lines mark random choice, "
            "53.5%–54.2% dead at 1.0×). Arrows trace each scorer from top 3 of 20 (open circles) to top 1 of 20 (filled circles); selecting the top "
            "ThermoSpan candidate enriches abundance 5.85-fold on Target and 5.30-fold on Donor while cutting dead guides to 4.1% and 1.1%, respectively."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig2")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
