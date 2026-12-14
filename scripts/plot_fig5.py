"""Generate Main Fig. 5: Outcome-blind E. coli genome-wide off-target ranking across
wild-type IS621, 4-bp vs 7-bp right-target guides, and donor half-match channels."""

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
    p2a = json.loads((fs.RESULTS_DIR / "m02_p2a_ecoli_extended.json").read_text())
    v03 = json.loads((fs.RESULTS_DIR / "v03_invivo_validation.json").read_text())

    wt_v03 = v03["ecoli_nz_cp053602_validation"]["wt_is621_outcome_blind_tbl"]
    wt_p2a = p2a["wt_is621"]
    all8 = p2a["p2a_fixed_all8"]
    rtg4 = p2a["p2a_fixed_4bp_rtg"]
    rtg7 = p2a["p2a_fixed_7bp_rtg"]

    fig = fs.make_figure(plot_height_mm=138.0)

    # Top row: Panel a (WT IS621 with 0.80 stop-bar) | Panel b (Programmed TBL stratified 4-bp / 7-bp / All-8)
    # Bottom row: Panel c (Decomposed DBL half-match channel, left) | Panel d (Paired bootstrap ΔAUPRC forest, right)
    gs_a = gridspec.GridSpec(1, 1, figure=fig, left=0.145, right=0.475, top=0.905, bottom=0.535)
    gs_b = gridspec.GridSpec(1, 1, figure=fig, left=0.555, right=0.985, top=0.905, bottom=0.535)
    gs_c = gridspec.GridSpec(1, 1, figure=fig, left=0.145, right=0.535, top=0.405, bottom=0.075)
    gs_d = gridspec.GridSpec(1, 1, figure=fig, left=0.715, right=0.985, top=0.405, bottom=0.075)

    # =========================================================================
    # PANEL A: Wild-type IS621 (15,649 CT-core sites, 162 in-pool / 173 total)
    # =========================================================================
    ax_a = fig.add_subplot(gs_a[0, 0])
    fs.clean_ax(ax_a, grid="x")

    wt_rows = [
        ("Biophysical 11-bp\n(default)", wt_p2a["BiophysSIM_v02_TBL"], PAL["hero"]),
        ("Opt-in 14-bp ext.\n(unprogrammed tail)", wt_p2a["BiophysSIM_Ext14bp_TBL"], PAL["hero_ext14"]),
        ("BridgeEvaluator\n11-mer", wt_p2a["BridgeEvaluator_11mer_NegLev"], PAL["be"]),
        ("Mononucleotide\nbaseline", wt_v03["M0_B54_Base_TBL"], PAL["m0"]),
        ("CRISPRoff\nphysical ΔG", wt_v03["CRISPRoff_Unfitted_NegDGphys"], PAL["crispr"]),
        ("14-mer\nLevenshtein", wt_p2a["Full14mer_NegLev"], PAL["full14"]),
    ]

    ya = np.arange(len(wt_rows))[::-1].astype(float)
    # Stop-bar threshold at 0.80
    ax_a.axvline(0.80, color=PAL["fail"], lw=1.0, linestyle="--", zorder=2)
    ax_a.axvspan(0.80, 1.18, color="#E8F8F2", alpha=0.45, zorder=0)

    for yi, (lbl, m, col) in zip(ya, wt_rows):
        au = m["auprc"]
        adj = m["total_recall_adjusted_auprc"]
        t50 = m["top50_hits"]
        # In-pool AUPRC bar (upper half) and total-recall-adjusted bar (lower half)
        ax_a.barh(yi + 0.14, au, height=0.28, color=col, alpha=0.88, edgecolor=PAL["ink"], lw=0.4, zorder=3)
        ax_a.barh(yi - 0.14, adj, height=0.24, color=col, alpha=0.35, edgecolor=col, lw=0.5, zorder=3)
        ax_a.text(au + 0.018, yi + 0.04, f"{au:.3f} ({t50}/50)", va="center", ha="left",
                  fontsize=4.75, fontweight="bold" if yi >= 4 else "normal",
                  color=col if yi >= 4 else PAL["ink"])

    ax_a.annotate(
        "Wild-type 0.80\nretention threshold\n(14-bp drops to 0.66)",
        xy=(0.80, 3.95), xytext=(0.985, 2.35),
        fontsize=4.55, fontweight="bold", color=PAL["fail"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc="#FEF2F2", ec=PAL["fail"], lw=0.48),
        arrowprops=dict(arrowstyle="->", color=PAL["fail"], lw=0.7, connectionstyle="arc3,rad=-0.15"),
    )
    ax_a.text(1.16, -0.45, "Native insertions concentrate\nat repetitive extragenic\npalindromic (REP) loci",
              fontsize=4.4, fontstyle="italic", color=PAL["muted"], ha="right", va="bottom",
              bbox=dict(boxstyle="round,pad=0.14", fc="#F8FAFC", ec=PAL["light_grey"], lw=0.4))

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([r[0] for r in wt_rows], fontsize=5.05)
    ax_a.set_xlim(0.0, 1.18)
    ax_a.set_ylim(-0.6, 5.65)
    ax_a.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_xlabel("Genome-wide AUPRC (dark: in-pool; light: recall-adj.)", fontsize=fs.AXIS_LABEL_FS - 0.35)
    fs.panel_label(ax_a, "a", "Wild-type IS621 off-target ranking (15,649 sites)", x_letter=-0.42, y_letter=1.08, x_sub=-0.26, y_sub=1.07)

    # =========================================================================
    # PANEL B: Programmed TBL channel stratified into 4-bp, 7-bp, and All 8
    # =========================================================================
    ax_b = fig.add_subplot(gs_b[0, 0])
    fs.clean_ax(ax_b, grid="y")

    groups = [
        ("4-bp right-target\n(4 constructs)", rtg4),
        ("7-bp right-target\n(4 constructs)", rtg7),
        ("All 8 programmed\n(149,738 sites)", all8),
    ]
    methods_b = [
        ("BridgeEval. 11-mer", "BridgeEvaluator_11mer_NegLev", "tbl_auprc_be11", PAL["be"]),
        ("Mononucleotide", "M0_B54_Base_TBL", "tbl_auprc_m0", PAL["m0"]),
        ("14-mer Levenshtein", "Full14mer_NegLev", "tbl_auprc_full14", PAL["full14"]),
        ("Biophysical 11-bp", "BiophysSIM_v02_TBL", "tbl_auprc_hero11", PAL["hero"]),
        ("Opt-in 14-bp ext.", "BiophysSIM_Ext14bp_TBL", "tbl_auprc_hero14_ext", PAL["hero_ext14"]),
    ]

    xg = np.arange(len(groups)).astype(float) * 1.15
    bw = 0.165
    offsets = np.linspace(-2 * bw, 2 * bw, len(methods_b))

    for mi, (mlbl, pkey, mkey, col) in enumerate(methods_b):
        for gi, (glbl, gdict) in enumerate(groups):
            x = xg[gi] + offsets[mi]
            pooled_au = gdict["tbl_pooled"][pkey]["auprc"]
            adj_au = gdict["tbl_pooled"][pkey]["total_recall_adjusted_auprc"]
            macro_au = gdict["tbl_macro_per_construct"][mkey]

            ax_b.bar(x, pooled_au, width=bw * 0.88, color=col, alpha=0.84, edgecolor=PAL["ink"], lw=0.4,
                     label=mlbl if gi == 0 else None, zorder=3)
            # Recall-adjusted AUPRC as inner horizontal dark tick mark inside bar
            ax_b.plot([x - bw * 0.36, x + bw * 0.36], [adj_au, adj_au], color=PAL["white"], lw=1.15, zorder=4)
            # Macro-averaged per-construct AUPRC as crisp diamond above/on bar
            ax_b.scatter([x], [macro_au], s=19, marker="D", color=PAL["white"], edgecolor=col, lw=0.95, zorder=6)

    # Highlight key lifts cleanly in open upper-right space (zero legend overlap)
    ax_b.annotate(
        f"Zero-param. 14-bp lift:\n0.151 → {rtg7['tbl_pooled']['BiophysSIM_Ext14bp_TBL']['auprc']:.3f}\n(AUROC = {rtg7['tbl_pooled']['BiophysSIM_Ext14bp_TBL']['auroc']:.3f})",
        xy=(xg[1] + offsets[4] + 0.03, rtg7["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"] + 0.015),
        xytext=(xg[2] - 0.12, 0.465),
        fontsize=4.55, fontweight="bold", color=PAL["hero_ext14"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc="#E8F8F2", ec=PAL["hero_ext14"], lw=0.48),
        arrowprops=dict(arrowstyle="->", color=PAL["hero_ext14"], lw=0.7, connectionstyle="arc3,rad=0.12"),
    )
    ax_b.text(xg[0] + offsets[3] - 0.02, rtg4["tbl_macro_per_construct"]["tbl_auprc_hero11"] + 0.020,
              f"0.238\nmacro", ha="center", va="bottom", fontsize=4.4, fontweight="bold", color=PAL["hero"])
    ax_b.text(xg[2] + offsets[3] - 0.10, all8["tbl_macro_per_construct"]["tbl_auprc_hero11"] + 0.020,
              f"0.277\nmacro", ha="center", va="bottom", fontsize=4.4, fontweight="bold", color=PAL["hero"])

    ax_b.set_xticks(xg)
    ax_b.set_xticklabels([g[0] for g in groups], fontsize=5.45)
    ax_b.set_xlim(-0.52, xg[-1] + 0.55)
    ax_b.set_ylim(0.0, 0.56)
    ax_b.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax_b.set_ylabel("Programmed target-channel AUPRC", fontsize=fs.AXIS_LABEL_FS - 0.1)

    # Legend including diamond = macro-avg, white tick = recall-adjusted
    handles_b, labels_b = ax_b.get_legend_handles_labels()
    h_mac = ax_b.scatter([], [], s=16, marker="D", color=PAL["white"], edgecolor=PAL["ink"], lw=0.9, label="Macro avg.")
    handles_b.append(h_mac)
    labels_b.append("Macro avg.")
    ax_b.legend(handles=handles_b, labels=labels_b, loc="upper left", ncol=2,
                fontsize=4.55, handlelength=1.0, handletextpad=0.25, columnspacing=0.6, borderaxespad=0.15)
    fs.panel_label(ax_b, "b", "Programmed target channel: 4-bp versus 7-bp regime split", x_letter=-0.16, y_letter=1.08, x_sub=-0.02, y_sub=1.07)

    # =========================================================================
    # PANEL C: Decomposed donor-binding loop (DBL) half-match channel
    # =========================================================================
    ax_c = fig.add_subplot(gs_c[0, 0])
    fs.clean_ax(ax_c, grid="x")

    dbl_p = all8["dbl_pooled"]
    dbl_m = all8["dbl_macro_per_construct"]
    dbl_rows = [
        ("Opt-in 14-bp\n(Target slope)", dbl_p["BiophysSIM_Ext14bp_TScale_DBL"], dbl_m["dbl_auprc_hero14_tscale"], PAL["hero_tscale"]),
        ("14-mer\nLevenshtein", dbl_p["Full14mer_NegLev_DBL"], dbl_m["dbl_auprc_full14"], PAL["full14"]),
        ("Opt-in 14-bp\n(Donor slope)", dbl_p["BiophysSIM_Ext14bp_DBL"], dbl_m["dbl_auprc_hero14_ext"], PAL["hero_ext14"]),
        ("Mononucleotide\nbaseline", dbl_p["M0_B54_Base_DBL"], None, PAL["m0"]),
        ("BridgeEvaluator\n11-mer", dbl_p["BridgeEvaluator_11mer_NegLev_DBL"], dbl_m["dbl_auprc_be11"], PAL["be"]),
        ("Biophysical\n11-bp", dbl_p["BiophysSIM_v02_DBL"], dbl_m["dbl_auprc_hero11"], PAL["hero"]),
    ]

    yc = np.arange(len(dbl_rows))[::-1].astype(float)
    for yi, (lbl, m, mac, col) in zip(yc, dbl_rows):
        au = m["auprc"]
        adj = m["total_recall_adjusted_auprc"]
        auroc = m["auroc"]
        ax_c.barh(yi + 0.14, au, height=0.28, color=col, alpha=0.86, edgecolor=PAL["ink"], lw=0.4, zorder=3)
        ax_c.barh(yi - 0.14, adj, height=0.24, color=col, alpha=0.34, edgecolor=col, lw=0.5, zorder=3)
        if mac is not None:
            ax_c.scatter([mac], [yi + 0.14], s=21, marker="D", color=PAL["white"], edgecolor=col, lw=0.95, zorder=6)
        x_txt = max(au, mac if mac is not None else au) + 0.010
        ax_c.text(x_txt, yi + 0.02, f"{au:.3f} (AUROC {auroc:.2f})", va="center", ha="left",
                  fontsize=4.65, fontweight="bold" if yi in (5, 3) else "normal",
                  color=col if yi in (5, 3) else PAL["ink"])

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([r[0] for r in dbl_rows], fontsize=5.05)
    ax_c.set_xlim(0.0, 0.385)
    ax_c.set_ylim(-0.6, 5.65)
    ax_c.set_xticks([0.0, 0.1, 0.2, 0.3])
    ax_c.set_xlabel("Donor half-match AUPRC (bars: pooled; ◇: macro avg.)", fontsize=fs.AXIS_LABEL_FS - 0.3)
    fs.panel_label(ax_c, "c", "Decomposed donor half-match channel (180,792 sites)", x_letter=-0.36, y_letter=1.08, x_sub=-0.20, y_sub=1.07)

    # =========================================================================
    # PANEL D: Paired bootstrap ΔAUPRC forest across genomic contrasts
    # =========================================================================
    ax_d = fig.add_subplot(gs_d[0, 0])
    fs.clean_ax(ax_d, grid="x")

    boot_rows = [
        ("All-8 target:\n11-bp vs BridgeEval.", all8["paired_boot_tbl_hero11_vs_be11"], PAL["hero"]),
        ("4-bp target:\n11-bp vs BridgeEval.", rtg4["paired_boot_tbl_hero11_vs_be11"], PAL["hero"]),
        ("7-bp target:\n14-bp vs 11-bp", rtg7["paired_boot_tbl_ext14_vs_hero11"], PAL["hero_ext14"]),
        ("7-bp target:\n14-bp vs 14-mer Lev.", rtg7["paired_boot_tbl_ext14_vs_full14"], PAL["hero_ext14"]),
        ("All-8 donor:\n14-bp vs 11-bp", all8["paired_boot_dbl_ext14_vs_hero11"], PAL["donor"]),
        ("All-8 donor:\n14-bp vs 14-mer Lev.", all8["paired_boot_dbl_ext14_vs_full14"], PAL["muted"]),
    ]

    yd = np.arange(len(boot_rows))[::-1].astype(float)
    ax_d.axvline(0.0, color=PAL["ink"], lw=0.75, linestyle="--", zorder=2)
    ax_d.axvspan(-0.18, 0.0, color="#FDECEC", alpha=0.45, zorder=0)

    for yi, (lbl, b, col) in zip(yd, boot_rows):
        dp = b["delta_auprc_pool"]
        lo, hi = b["ci95_pool"]
        ax_d.plot([lo, hi], [yi, yi], color=col, lw=1.45, zorder=3)
        ax_d.scatter([dp], [yi], s=22, color=col, edgecolor=PAL["white"], lw=0.4, zorder=5)
        sign = "+" if dp >= 0 else ""
        ax_d.text(hi + 0.012, yi, f"{sign}{dp:.3f}", va="center", ha="left",
                  fontsize=4.65, fontweight="bold" if lo > 0 else "normal", color=col)

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([r[0] for r in boot_rows], fontsize=4.95)
    ax_d.set_xlim(-0.175, 0.525)
    ax_d.set_ylim(-0.6, 5.65)
    ax_d.set_xticks([-0.1, 0.0, 0.1, 0.2, 0.3, 0.4])
    ax_d.set_xlabel("Paired bootstrap ΔAUPRC (95% CI)", fontsize=fs.AXIS_LABEL_FS - 0.2)
    fs.panel_label(ax_d, "d", "Paired genomic precision gains", x_letter=-0.56, y_letter=1.08, x_sub=-0.38, y_sub=1.07)

    # Canonical §6.4 baked-in legend
    title = "Fig. 5 | Outcome-blind *E. coli* genome-wide off-target ranking and the 14-bp right-arm extension regime split."
    overview = (
        "Evaluated strictly zero-shot across outcome-blind CT-core sequence candidate pools on the *E. coli* BL21(DE3) genome (CP053602.1, 4.56 Mb), "
        "the frozen 11-bp biophysical model nearly doubles wild-type precision, while a zero-parameter 14-bp analytical extension sharply separates "
        "programmed 7-bp right-target guides from wild-type 4-bp guides."
    )
    panels = [
        (
            "a)",
            "Wild-type IS621 target-channel ranking across 15,649 CT-core genomic sites within Hamming distance ≤ 4 (162 in-pool and 173 total empirical "
            "insertions, predominantly concentrated at native repetitive extragenic palindromic loci). Dark bars show in-pool AUPRC (with Top-50 hit "
            "counts); light lower bars show total-recall-adjusted AUPRC penalising out-of-filter insertions. The frozen 11-bp biophysical scorer reaches "
            "AUPRC = 0.850 (0.797 recall-adjusted; 47/50 top hits) versus 0.459 for BridgeEvaluator 11-mer (25/50), 0.448 for mononucleotide (6/50), "
            "0.353 for unfitted CRISPRoff (1/50) and 0.331 for 14-mer Levenshtein (28/50). Applying the 14-bp extension degrades wild-type AUPRC to 0.660, "
            "crossing below the 0.80 retention threshold (red dashed line) because native insertions mismatch at unprogrammed positions 12–14."
        ),
        (
            "b)",
            "Programmed target-binding loop channel across 149,738 post-correction genomic sites (eight constructs, stratified into four 4-bp and four 7-bp "
            "right-target guides plus all eight combined). Bars show pooled in-pool AUPRC, white horizontal ticks mark total-recall-adjusted AUPRC and "
            "open diamonds mark macro-averaged per-construct AUPRC. Default 11-bp biophysical scoring leads 4-bp right-target guides (0.148 pooled / "
            "0.238 macro versus 0.095 / 0.105 14-mer Levenshtein and 0.044 / 0.083 BridgeEvaluator) and all-eight macro-averaged precision (0.277 versus "
            "0.165 and 0.117). On 7-bp right-target guides, the opt-in zero-parameter 14-bp extension lifts AUPRC from 0.151 to 0.358 (AUROC = 0.994)."
        ),
        (
            "c)",
            "Decomposed donor-binding loop half-match channel (180,792 sites, 51 in-pool insertions). Default 11-bp biophysical scoring (AUPRC = 0.049, "
            "AUROC = 0.873) is lifted by the zero-parameter 14-bp extension to 0.079 pooled (0.135 macro) using the development donor slope and to 0.146 "
            "pooled (0.240 macro, AUROC = 0.919) using the target slope, matching 14-mer Levenshtein (0.142 pooled, 0.214 macro)."
        ),
        (
            "d)",
            "Paired site-level bootstrap ΔAUPRC (95% CI) across key genomic contrasts confirming significant precision gains for 11-bp biophysical scoring "
            "over BridgeEvaluator 11-mer (+0.088, 95% CI +0.043 to +0.164), for opt-in 14-bp over 14-mer Levenshtein on 7-bp right-target guides "
            "(+0.150, +0.035 to +0.301) and for 14-bp donor extension over 11-bp (+0.030, +0.011 to +0.059)."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig5")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
