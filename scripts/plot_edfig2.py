"""Generate Extended Data Fig. 2: Per-construct E. coli off-target precision heatmap &
4-bp on-target fix slopegraph, Guo et al. (2026) stem trimming, and human enIS621 boundary."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def pretty_construct(name: str) -> str:
    """Convert raw construct string into plain scientific English with zero underscores."""
    num = "1"
    for k in ("1", "2", "3", "4"):
        if f"RNA_{k}" in name:
            num = k
            break
    rtg = "4-bp" if "4bp" in name else "7-bp"
    return f"Guide {num}\n({rtg})"


def main() -> None:
    p2a = json.loads((fs.RESULTS_DIR / "m02_p2a_ecoli_extended.json").read_text())
    v03 = json.loads((fs.RESULTS_DIR / "v03_invivo_validation.json").read_text())
    mech = json.loads((fs.RESULTS_DIR / "m02_p1_mechanistic_anatomy.json").read_text())

    fig = fs.make_figure(plot_height_mm=152.0)

    # Top row: Panel a1 (5x8 annotated heatmap) | cbar | Panel a2 (Before vs after exclusion slopegraph)
    # Bottom row: Panel b (WT-anchored lollipop stem trimming) | Panel c (Human n=8 heatmap + chance-anchored OXA1L lollipop)
    gs_a1 = gridspec.GridSpec(1, 2, figure=fig, left=0.148, right=0.635, top=0.895, bottom=0.565, width_ratios=[22.0, 0.9], wspace=0.06)
    gs_a2 = gridspec.GridSpec(1, 1, figure=fig, left=0.735, right=0.985, top=0.895, bottom=0.565)
    gs_b = gridspec.GridSpec(1, 1, figure=fig, left=0.125, right=0.455, top=0.425, bottom=0.075)
    gs_c = gridspec.GridSpec(1, 2, figure=fig, left=0.585, right=0.985, top=0.425, bottom=0.075, width_ratios=[1.42, 0.85], wspace=0.50)

    # =========================================================================
    # PANEL A1: 5x8 Per-construct E. coli AUPRC annotated heatmap
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_a1[0, 0])
    ax_cb = fig.add_subplot(gs_a1[0, 1])

    per_c = p2a["p2a_fixed_all8"]["per_construct"]
    ordered = [r for r in per_c if r["rtg_type"] == "4bp-RTG"] + [r for r in per_c if r["rtg_type"] == "7bp-RTG"]

    row_specs = [
        ("BridgeEval. 11-mer", "tbl_auprc_be11"),
        ("14-mer Levenshtein", "tbl_auprc_full14"),
        ("ThermoSpan 11-bp", "tbl_auprc_hero11"),
        ("Opt-in 14-bp ext.", "tbl_auprc_hero14_ext"),
        ("Donor ch. (14-bp T-sl.)", "dbl_auprc_hero14_tscale"),
    ]
    mat_a = np.array([[r[key] for r in ordered] for _, key in row_specs], dtype=np.float64)

    im = ax_a1.imshow(mat_a, cmap=fs.CMAP_AUTUMN_SEQ, vmin=0.0, vmax=0.58, aspect="auto")

    # Winning target-channel row (rows 0..3) in each column gets a bold gold/dark highlight box
    for col_i in range(mat_a.shape[1]):
        best_r = int(np.argmax(mat_a[:4, col_i]))
        for row_i in range(mat_a.shape[0]):
            val = mat_a[row_i, col_i]
            txt_col = PAL["white"] if val > 0.34 else PAL["ink"]
            ax_a1.text(col_i, row_i, f"{val:.2f}", ha="center", va="center", fontsize=4.65,
                       fontweight="bold" if (row_i == best_r or row_i == 4) else "normal",
                       color=txt_col, zorder=4)
        rect = Rectangle((col_i - 0.47, best_r - 0.46), 0.94, 0.92,
                         fill=False, edgecolor=PAL["ink"], linewidth=1.15, zorder=5)
        ax_a1.add_patch(rect)

    # Dividers: vertical between 4-bp and 7-bp; horizontal separating target rows from donor channel row
    ax_a1.axvline(3.5, color=PAL["ink"], lw=1.1, linestyle="--", zorder=5)
    ax_a1.axhline(3.5, color=PAL["white"], lw=2.0, zorder=5)
    ax_a1.axhline(3.5, color=PAL["ink"], lw=0.75, zorder=6)

    ax_a1.text(1.5, -0.66, "4-bp right-target guides", ha="center", va="bottom", fontsize=5.1, fontweight="bold", color=PAL["ink"])
    ax_a1.text(5.5, -0.66, "7-bp right-target guides", ha="center", va="bottom", fontsize=5.1, fontweight="bold", color=PAL["ink"])

    ax_a1.set_xticks(range(len(ordered)))
    ax_a1.set_xticklabels([pretty_construct(r["construct"]) for r in ordered], fontsize=4.8)
    ax_a1.set_yticks(range(len(row_specs)))
    ax_a1.set_yticklabels([lbl for lbl, _ in row_specs], fontsize=5.0)
    for sp in ("top", "right", "bottom", "left"):
        ax_a1.spines[sp].set_visible(True)
        ax_a1.spines[sp].set_linewidth(0.55)
        ax_a1.spines[sp].set_color(PAL["ink"])

    cb = fig.colorbar(im, cax=ax_cb)
    cb.ax.tick_params(labelsize=4.7, width=0.5, length=2.0)
    cb.set_label("Per-construct AUPRC", fontsize=5.4, labelpad=2.5)
    cb.outline.set_linewidth(0.55)

    # =========================================================================
    # PANEL A2: Before- vs After-4-bp on-target exclusion fix (paired slopegraph)
    # =========================================================================
    ax_a2 = fig.add_subplot(gs_a2[0, 0])
    fs.clean_ax(ax_a2, grid="y")
    bug = p2a["t11_d8_bug_comparison"]["v03_buggy_all8"]
    fix = p2a["t11_d8_bug_comparison"]["p2a_fixed_all8"]

    fix_items = [
        ("11-bp pool.", bug["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"], fix["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"], PAL["hero"], "--"),
        ("14-bp pool.", bug["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"], fix["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"], PAL["hero_ext14"], "--"),
        ("11-bp macro", bug["tbl_macro_per_construct"]["tbl_auprc_hero11"], fix["tbl_macro_per_construct"]["tbl_auprc_hero11"], PAL["hero"], "-"),
        ("14-bp macro", bug["tbl_macro_per_construct"]["tbl_auprc_hero14_ext"], fix["tbl_macro_per_construct"]["tbl_auprc_hero14_ext"], PAL["hero_ext14"], "-"),
    ]
    for lbl, v_pre, v_post, col, ls in fix_items:
        ax_a2.plot([0.0, 1.0], [v_pre, v_post], color=col, lw=1.65, linestyle=ls, zorder=3)
        ax_a2.scatter([0.0], [v_pre], s=22, marker="o", color=PAL["white"], edgecolor=col, lw=1.0, zorder=5)
        ax_a2.scatter([1.0], [v_post], s=26, marker="o", color=col, edgecolor=PAL["white"], lw=0.45, zorder=6)
        ax_a2.text(-0.07, v_pre, f"{v_pre:.3f}", ha="right", va="center", fontsize=4.5, color=PAL["ink"])
        ax_a2.text(1.07, v_post, f"{v_post:.3f}  {lbl}", ha="left", va="center", fontsize=4.55, fontweight="bold", color=PAL["ink"])

    ax_a2.set_xticks([0.0, 1.0])
    ax_a2.set_xticklabels(["Before fix\n(4 leaked)", "After fix\n(0 leaked)"], fontsize=4.95)
    ax_a2.set_xlim(-0.42, 2.02)
    ax_a2.set_ylim(0.09, 0.35)
    ax_a2.set_yticks([0.10, 0.15, 0.20, 0.25, 0.30, 0.35])
    ax_a2.set_ylabel("All-8 target AUPRC", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_a2.set_title("On-target exclusion fix", fontsize=5.8, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")

    fs.panel_label(ax_a1, "a", "Per-construct E. coli off-target precision and on-target exclusion correction",
                   x_letter=-0.26, y_letter=1.10, x_sub=-0.12, y_sub=1.09)

    # =========================================================================
    # PANEL B: Guo et al. (2026) MOESM11 stem-trimming fold changes (WT-anchored lollipop)
    # =========================================================================
    ax_b = fig.add_subplot(gs_b[0, 0])
    fs.clean_ax(ax_b, grid="x")

    stems = mech["guo2026_post_csy4_split_check"]["moesm11_fig1i_stem_trim"]
    yb = np.arange(len(stems))[::-1].astype(float)
    ax_b.axvline(1.0, color=PAL["ink"], lw=0.85, linestyle="--", zorder=2)

    for yi, row in zip(yb, stems):
        mfc = row["mean_fold_change"]
        reps = row["reps"]
        if row["variant"] == "Delete-2bp":
            col = PAL["hero_ext14"]
        elif mfc >= 1.5:
            col = PAL["hero"]
        elif row["variant"] == "WT":
            col = PAL["slate"]
        else:
            col = PAL["mid_grey"]

        if row["variant"] != "WT":
            ax_b.plot([1.0, mfc], [yi, yi], color=col, lw=1.65, alpha=0.82, zorder=3)
        ax_b.scatter(reps, [yi] * len(reps), s=11, color=PAL["white"], edgecolor=PAL["ink"], lw=0.55, zorder=4)
        ax_b.scatter([mfc], [yi], s=28, marker="D", color=col, edgecolor=PAL["white"], lw=0.45, zorder=5)

        if row["variant"] in ("Delete-2bp", "Retain-6bp", "Retain-2bp", "Retain-0bp", "Delete-R2-2bp"):
            ax_b.text(max(max(reps), mfc) + 0.09, yi, f"{mfc:.2f}×", va="center", ha="left", fontsize=4.65,
                      fontweight="bold" if row["variant"] == "Delete-2bp" else "normal", color=PAL["ink"])
        elif row["variant"] in ("Linker", "Delete-R1-2bp"):
            ax_b.text(min(min(reps), mfc) - 0.06, yi, f"{mfc:.2f}×", va="center", ha="right", fontsize=4.4, color=PAL["ink"])

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r["variant"].replace("-", " ") for r in stems], fontsize=4.95)
    ax_b.set_xlim(-0.34, 3.35)
    ax_b.set_ylim(-0.6, len(stems) - 0.35)
    ax_b.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    ax_b.set_xlabel("Relative activity fold change vs wild type", fontsize=fs.AXIS_LABEL_FS - 0.15)
    fs.panel_label(ax_b, "b", "Stem-trimming fold changes (Guo et al. 2026)", x_letter=-0.38, y_letter=1.08, x_sub=-0.20, y_sub=1.07)

    # =========================================================================
    # PANEL C: Human endogenous enIS621 (n = 8) boundary & OXA1L GUIDE-seq lollipop
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    hum = v03["human_enis621_guo2026_validation"]
    n8_rows = hum["endogenous_human_loci_transfer_boundary_n8"]

    cond_order = [
        ("IS621-bRNA", "IS621 bRNA"),
        ("IS621-ebRNA", "IS621 ebRNA"),
        ("enIS621-bRNA", "enIS621 bRNA"),
        ("enIS621-ebRNA", "enIS621 ebRNA"),
        ("enIS621-tbRNA", "enIS621 tbRNA*"),
        ("enIS621-tebRNA", "enIS621 tebRNA*"),
    ]
    lookup = {(r["condition"], r["sheet"]): r for r in n8_rows}
    mat = np.zeros((len(cond_order), 4), dtype=np.float64)
    for i, (ckey, _) in enumerate(cond_order):
        r2d = lookup[(ckey, "Fig. 2d")]
        r2f = lookup[(ckey, "Fig. 2f")]
        mat[i, 0] = r2d["spearman_vs_pct"]
        mat[i, 1] = r2f["spearman_vs_pct"]
        mat[i, 2] = r2d["spearman_m0_b54"]
        mat[i, 3] = r2f["spearman_m0_b54"]

    ax_c1.imshow(mat, cmap=fs.CMAP_SLATE_TERRA_DIV, vmin=-0.85, vmax=0.85, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_col = PAL["white"] if abs(val) > 0.50 else PAL["ink"]
            sign = "+" if val > 0 else ""
            ax_c1.text(j, i, f"{sign}{val:.2f}", ha="center", va="center", fontsize=4.75,
                       fontweight="bold" if abs(val) > 0.50 else "normal", color=txt_col)
    ax_c1.axvline(1.5, color=PAL["ink"], lw=0.9)
    ax_c1.set_xticks([0, 1, 2, 3])
    ax_c1.set_xticklabels(["Thermo-\nSpan A1", "Thermo-\nSpan A2", "Mono-\nnuc. A1", "Mono-\nnuc. A2"], fontsize=4.35)
    ax_c1.set_yticks(range(len(cond_order)))
    ax_c1.set_yticklabels([lbl for _, lbl in cond_order], fontsize=4.95)
    for sp in ("top", "right", "bottom", "left"):
        ax_c1.spines[sp].set_visible(True)
        ax_c1.spines[sp].set_linewidth(0.55)
        ax_c1.spines[sp].set_color(PAL["ink"])
    ax_c1.set_title("Human loci Spearman ρ (n = 8)", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")
    ax_c1.text(0.5, -0.19,
               "A1: 82-bp donor (Fig. 2d); A2: 2.3-kb plasmid donor (Fig. 2f)\n*177-nt core proxy for 280-nt split scaffold",
               transform=ax_c1.transAxes, fontsize=4.1, fontstyle="italic", color=PAL["ink"], ha="center", va="top")

    # c2: OXA1L GUIDE-seq AUROC as chance-anchored (0.50) lollipop
    fs.clean_ax(ax_c2, grid="y")
    oxa_items = [
        ("Target\n(n = 11)", hum["oxa1l_guideseq_tbrna_target_hero"]["auroc_vs_nobrna"], PAL["target"]),
        ("Donor\n(n = 17)", hum["oxa1l_guideseq_tebrna_donor_hero"]["auroc_vs_nobrna"], PAL["donor"]),
        ("Pooled\n(n = 28)", hum["oxa1l_guideseq_pooled_matched_channel"]["auroc_vs_nobrna"], PAL["slate"]),
    ]
    xo = np.arange(len(oxa_items)).astype(float)
    ax_c2.axhline(0.50, color=PAL["fail"], lw=0.9, linestyle="--", zorder=2)
    ax_c2.axhspan(0.35, 0.50, color=PAL["tint_fail"], alpha=0.55, zorder=0)
    for xi, (lbl, au, col) in zip(xo, oxa_items):
        ax_c2.plot([xi, xi], [0.50, au], color=col, lw=2.0, alpha=0.85, zorder=3)
        ax_c2.scatter([xi], [au], s=36, color=col, edgecolor=PAL["white"], lw=0.55, zorder=5)
        ax_c2.text(xi, au + 0.025, f"{au:.3f}", ha="center", va="bottom", fontsize=4.75, fontweight="bold", color=PAL["ink"])
    ax_c2.text(1.0, 0.96, "No CT-core motif\nenrichment above\nno-guide control", ha="center", va="top",
               fontsize=4.35, fontstyle="italic", color=PAL["ink"],
               bbox=dict(boxstyle="round,pad=0.14", fc=PAL["panel_bg"], ec="none", lw=0))
    ax_c2.text(2.42, 0.48, "0.50 chance", ha="right", va="top", fontsize=4.25, color=PAL["ink"], fontstyle="italic")
    ax_c2.set_xticks(xo)
    ax_c2.set_xticklabels([x[0] for x in oxa_items], fontsize=4.8)
    ax_c2.set_xlim(-0.52, 2.52)
    ax_c2.set_ylim(0.35, 1.00)
    ax_c2.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax_c2.set_ylabel("OXA1L GUIDE-seq AUROC", fontsize=fs.AXIS_LABEL_FS - 0.3)
    ax_c2.set_title("OXA1L boundary", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")

    fs.panel_label(ax_c1, "c", "Human chromosomal enIS621 transfer boundary", x_letter=-0.42, y_letter=1.10, x_sub=-0.20, y_sub=1.09)

    # Canonical §6.4 baked-in legend
    title = "Extended Data Fig. 2 | Per-construct *E. coli* precision, stem trimming and human chromosomal transfer boundaries."
    overview = (
        "Per-construct *E. coli* breakdowns verify consistent ThermoSpan gains across individual 4-bp and 7-bp right-target guides "
        "before and after correcting intended on-target exclusion, whereas mammalian chromosomal datasets delineate explicit out-of-regime limits."
    )
    panels = [
        (
            "a)",
            "Left: annotated heatmap of per-construct AUPRC across all eight programmed *E. coli* constructs (four 4-bp and four 7-bp right-target "
            "guides; outlined cells mark the highest-AUPRC target-channel scorer per construct) comparing BridgeEvaluator 11-mer, 14-mer Levenshtein, "
            "default 11-bp ThermoSpan and opt-in 14-bp ThermoSpan above the decomposed donor half-match channel (14-bp target-slope scaling). "
            "Right: paired slopegraph of all-eight pooled (dashed) and macro-averaged (solid) target-channel AUPRC before (open circles, four "
            "leaked rows) versus after (filled circles, zero leaked rows) fixing intended on-target exclusion for 4-bp right-target constructs "
            "(11-bp pooled AUPRC lifts from 0.129 to 0.143; macro AUPRC from 0.245 to 0.277)."
        ),
        (
            "b)",
            "Wild-type-anchored diverging lollipop plot of relative recombination fold changes (diamonds, mean; open circles, three individual "
            "replicates) across stem-trimming variants reported by Guo et al. (2026) relative to wild type (dashed vertical line at 1.0), peaking "
            "at 2.64-fold for Delete 2 bp."
        ),
        (
            "c)",
            "Left: Spearman rank correlation matrix across eight endogenous human chromosomal loci (*n* = 8, severely underpowered) comparing "
            "wild-type IS621 and engineered cationic enIS621 recombinases across intact and 280-nt split scaffolds (tbRNA and tebRNA proxied via "
            "177-nt cores) across two independent assays (A1: 82-bp donor, Guo et al. 2026 Fig. 2d; A2: 2.3-kb plasmid donor, Guo et al. 2026 "
            "Fig. 2f; *ρ* = −0.69 to +0.14), confirming absence of zero-shot bacterial-to-human transfer. Right: chance-anchored (0.50 dashed line) "
            "lollipop plot of OXA1L GUIDE-seq AUROC versus no-guide controls (0.657 Target, 0.571 Donor, 0.607 pooled), noting that Guo et al. "
            "demonstrated OXA1L GUIDE-seq lacked CT-core enrichment above no-guide background."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "edfig2")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
