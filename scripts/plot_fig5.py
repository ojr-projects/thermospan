"""Generate Main Fig. 5: Outcome-blind E. coli genome-wide off-target PR/ROC curves across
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


def plot_pr_step(ax, curve_dict: dict, color: str, lw: float = 0.8, ls: str = "-",
                 label: str | None = None, shade: bool = False, zorder: int = 4) -> None:
    rec = np.asarray(curve_dict["recall"], dtype=np.float64)
    prec = np.asarray(curve_dict["precision"], dtype=np.float64)
    ax.step(rec, prec, where="pre", color=color, lw=lw, linestyle=ls, label=label, zorder=zorder)
    if shade:
        ax.fill_between(rec, 0.0, prec, step="pre", color=color, alpha=0.08, zorder=zorder - 2)


def main() -> None:
    curves = json.loads((fs.RESULTS_DIR / "m02b_ecoli_curves.json").read_text())
    p2a = json.loads((fs.RESULTS_DIR / "m02_p2a_ecoli_extended.json").read_text())
    v03 = json.loads((fs.RESULTS_DIR / "v03_invivo_validation.json").read_text())

    wt_v03 = v03["ecoli_nz_cp053602_validation"]["wt_is621_outcome_blind_tbl"]
    wt_p2a = p2a["wt_is621"]
    all8 = p2a["p2a_fixed_all8"]
    rtg4 = p2a["p2a_fixed_4bp_rtg"]
    rtg7 = p2a["p2a_fixed_7bp_rtg"]

    fig = fs.make_figure(plot_height_mm=152.0)

    # 2x2 high-density composite (zero bar charts: PR curves, ROC curve, bootstrap forest):
    # Top row: Panel a (WT PR curves) | Panel b (b1 4-bp PR + b2 7-bp PR)
    # Bottom row: Panel c (c1 DBL PR + c2 DBL ROC) | Panel d (Paired bootstrap ΔAUPRC forest)
    gs_a = gridspec.GridSpec(1, 1, figure=fig, left=0.070, right=0.450, top=0.910, bottom=0.555)
    gs_b = gridspec.GridSpec(1, 2, figure=fig, left=0.530, right=0.985, top=0.842, bottom=0.555, wspace=0.10)
    gs_c = gridspec.GridSpec(1, 2, figure=fig, left=0.070, right=0.550, top=0.415, bottom=0.075, wspace=0.25)
    gs_d = gridspec.GridSpec(1, 1, figure=fig, left=0.735, right=0.985, top=0.415, bottom=0.075)

    # =========================================================================
    # PANEL A: Wild-type IS621 Precision-Recall (15,649 CT-core sites)
    # =========================================================================
    ax_a = fig.add_subplot(gs_a[0, 0])
    fs.clean_ax(ax_a, grid="both")

    wt_c = curves["wt_is621"]["models"]
    wt_specs = [
        ("BiophysSIM_v02_TBL", "ThermoSpan 11-bp (default)", PAL["hero"], 1.05, "-", True, wt_p2a["BiophysSIM_v02_TBL"], 6),
        ("BiophysSIM_Ext14bp_TBL", "ThermoSpan 14-bp (opt-in)", PAL["hero_ext14"], 0.90, "-", False, wt_p2a["BiophysSIM_Ext14bp_TBL"], 5),
        ("BridgeEvaluator_11mer_NegLev", "BridgeEval. 11-mer", PAL["be"], 0.65, "-", False, wt_p2a["BridgeEvaluator_11mer_NegLev"], 4),
        ("M0_B54_Base_TBL", "Mononucleotide", PAL["m0"], 0.65, "--", False, wt_v03["M0_B54_Base_TBL"], 3),
        ("CRISPRoff_Unfitted_NegDGphys", "CRISPRoff ΔG", PAL["crispr"], 0.65, ":", False, wt_v03["CRISPRoff_Unfitted_NegDGphys"], 3),
        ("Full14mer_NegLev", "14-mer Levenshtein", PAL["full14"], 0.65, "-.", False, wt_p2a["Full14mer_NegLev"], 4),
    ]
    for key, lbl, col, lw, ls, sh, stat, zo in wt_specs:
        au = stat["auprc"]
        t50 = stat["top50_hits"]
        plot_pr_step(ax_a, wt_c[key], color=col, lw=lw, ls=ls, shade=sh, zorder=zo,
                     label=f"{lbl}: {au:.3f} ({t50}/50)")

    # Compact legend in lower-left open zone
    leg_a = ax_a.legend(loc="lower left", bbox_to_anchor=(0.01, 0.01), fontsize=4.15,
                        handlelength=1.25, handletextpad=0.35, borderaxespad=0.15,
                        frameon=True, facecolor=PAL["white"], edgecolor=PAL["light_grey"], framealpha=0.92)
    leg_a.get_frame().set_linewidth(0.45)

    # Wild-type 0.80 retention threshold badge in clean open mid-left white gap (0.50..0.73)
    ax_a.text(
        0.04, 0.635,
        "WT 0.80 AUPRC bar:\nThermoSpan 11-bp: 0.850 (PASS)\nThermoSpan 14-bp: 0.660 (FAIL)",
        transform=ax_a.transAxes, fontsize=4.1, fontweight="bold", color=PAL["ink"],
        ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.15", fc=PAL["white"], ec=PAL["fail"], lw=0.55, alpha=0.96),
    )
    ax_a.text(
        0.99, 0.98,
        "REP-concentrated\nnative loci",
        transform=ax_a.transAxes, fontsize=4.2, fontstyle="italic", color=PAL["ink"],
        ha="right", va="top",
    )

    ax_a.set_xlim(0.0, 1.01)
    ax_a.set_ylim(0.0, 1.03)
    ax_a.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_xlabel("Recall (in-pool WT insertions)", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a.set_ylabel("Precision", fontsize=fs.AXIS_LABEL_FS - 0.1)
    fs.panel_label(ax_a, "a", "Wild-type IS621 precision–recall (15,649 sites)", x_letter=-0.16, y_letter=1.08, x_sub=-0.02, y_sub=1.07)

    # =========================================================================
    # PANEL B: Programmed TBL channel PR curves (4-bp vs 7-bp regime split)
    # =========================================================================
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    b_models = [
        ("BiophysSIM_v02_TBL", "ThermoSpan 11-bp (default)", PAL["hero"], "-", "tbl_auprc_hero11"),
        ("BiophysSIM_Ext14bp_TBL", "ThermoSpan 14-bp (opt-in)", PAL["hero_ext14"], "-", "tbl_auprc_hero14_ext"),
        ("Full14mer_NegLev", "14-mer Levenshtein", PAL["full14"], "-.", "tbl_auprc_full14"),
        ("M0_B54_Base_TBL", "Mononucleotide", PAL["m0"], "--", "tbl_auprc_m0"),
        ("BridgeEvaluator_11mer_NegLev", "BridgeEval. 11-mer", PAL["be"], ":", "tbl_auprc_be11"),
    ]

    for ax, ckey, gdict, subtitle, is_7bp in [
        (ax_b1, "prog_4bp_tbl", rtg4, "4-bp right-target (4 constructs)", False),
        (ax_b2, "prog_7bp_tbl", rtg7, "7-bp right-target (4 constructs)", True),
    ]:
        fs.clean_ax(ax, grid="both")
        ax.set_title(subtitle, fontsize=5.6, fontweight="bold",
                     color=PAL["ink"], pad=2.5, loc="left")
        m_curves = curves[ckey]["models"]
        for key, lbl, col, ls, _ in b_models:
            is_hero_here = (key == "BiophysSIM_v02_TBL" and not is_7bp) or (key == "BiophysSIM_Ext14bp_TBL" and is_7bp)
            lw = 0.95 if is_hero_here else (0.80 if "Biophys" in key else 0.60)
            zo = 6 if is_hero_here else (5 if "Biophys" in key else 3)
            plot_pr_step(ax, m_curves[key], color=col, lw=lw, ls=ls, shade=is_hero_here, zorder=zo,
                         label=lbl if not is_7bp else None)

        ax.set_xlim(0.0, 1.01)
        ax.set_ylim(0.0, 1.03)
        ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
        ax.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
        ax.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
        p_sub = gdict["tbl_pooled"]
        m_sub = gdict["tbl_macro_per_construct"]

        # Summary strip in place of a five-line number table: pooled (filled) and
        # per-construct macro (open) AUPRC for the same five scorers, same colours.
        axi = ax.inset_axes([0.405, 0.520, 0.575, 0.350])
        axi.set_facecolor(PAL["white"])
        axi.patch.set_alpha(0.93)
        for sp in ("top", "right", "left"):
            axi.spines[sp].set_visible(False)
        axi.spines["bottom"].set_linewidth(0.45)
        axi.spines["bottom"].set_color(PAL["mid_grey"])
        axi.tick_params(axis="x", direction="out", width=0.4, length=1.5,
                        colors=PAL["muted"], labelsize=3.6, pad=1.0)
        axi.set_yticks([])

        strip = sorted(
            ((p_sub[k]["auprc"], m_sub[mk], c) for k, _l, c, _ls, mk in b_models),
            key=lambda r: r[0],
        )
        for yi, (pooled, macro, col) in enumerate(strip):
            axi.plot([0.0, 0.42], [yi, yi], color=PAL["light_grey"], lw=0.35,
                     linestyle=(0, (1.0, 1.8)), zorder=1)
            axi.plot([min(pooled, macro), max(pooled, macro)], [yi, yi],
                     color=col, lw=0.7, alpha=0.65, zorder=3)
            axi.scatter([macro], [yi], s=5.5, facecolor=PAL["white"], edgecolor=col, lw=0.6, zorder=4)
            axi.scatter([pooled], [yi], s=6.5, color=col, edgecolor=PAL["white"], lw=0.25, zorder=5)
        best = strip[-1]
        axi.text(max(best[0], best[1]) + 0.016, len(strip) - 1, f"{best[0]:.3f}",
                 fontsize=3.9, fontweight="bold", color=PAL["ink"], va="center", ha="left")

        axi.set_xlim(0.0, 0.52)
        axi.set_ylim(-0.75, len(strip) - 0.35)
        axi.set_xticks([0.0, 0.2, 0.4])
        axi.set_xticklabels(["0", "0.2", "0.4"])
        axi.text(0.0, 1.10, "AUPRC: pooled ● / per-construct ○", transform=axi.transAxes,
                 fontsize=3.9, color=PAL["ink"], ha="left", va="bottom")

        if not is_7bp:
            ax.set_ylabel("Precision", fontsize=fs.AXIS_LABEL_FS - 0.1)
        else:
            ax.set_yticklabels([])

    # Shared legend strip neatly above b1 & b2 (clear of panel titles)
    hb, lb = ax_b1.get_legend_handles_labels()
    fig.legend(handles=hb, labels=lb, loc="upper left", bbox_to_anchor=(0.522, 0.935),
               ncol=3, fontsize=4.25, handlelength=1.2, handletextpad=0.25, columnspacing=0.55, frameon=False)
    fig.text(0.757, 0.502, "Recall (programmed target channel, 149,738 sites)",
             fontsize=fs.AXIS_LABEL_FS - 0.15, color=PAL["ink"], ha="center", va="bottom")
    fs.panel_label(ax_b1, "b", "Programmed target channel: 4-bp versus 7-bp regime split",
                   x_letter=-0.16, y_letter=1.34, x_sub=-0.02, y_sub=1.33)

    # =========================================================================
    # PANEL C: Decomposed donor half-match channel (c1 PR + c2 ROC curves)
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    dbl_c = curves["prog_all8_dbl"]["models"]
    dbl_p = all8["dbl_pooled"]
    dbl_m = all8["dbl_macro_per_construct"]
    dbl_specs = [
        ("BiophysSIM_Ext14bp_TScale_DBL", "ThermoSpan 14-bp (T-sl.)", PAL["hero_tscale"], 0.90, "-", dbl_p["BiophysSIM_Ext14bp_TScale_DBL"], dbl_m["dbl_auprc_hero14_tscale"], 6),
        ("BiophysSIM_Ext14bp_DBL", "ThermoSpan 14-bp (D-sl.)", PAL["hero_ext14"], 0.80, "-", dbl_p["BiophysSIM_Ext14bp_DBL"], dbl_m["dbl_auprc_hero14_ext"], 5),
        ("BiophysSIM_v02_DBL", "ThermoSpan 11-bp", PAL["hero"], 0.80, "-", dbl_p["BiophysSIM_v02_DBL"], dbl_m["dbl_auprc_hero11"], 4),
        ("Full14mer_NegLev_DBL", "14-mer Lev.", PAL["full14"], 0.60, "-.", dbl_p["Full14mer_NegLev_DBL"], dbl_m["dbl_auprc_full14"], 5),
        ("M0_B54_Base_DBL", "Mononuc.", PAL["m0"], 0.60, "--", dbl_p["M0_B54_Base_DBL"], None, 3),
        ("BridgeEvaluator_11mer_NegLev_DBL", "BridgeEval.", PAL["be"], 0.60, ":", dbl_p["BridgeEvaluator_11mer_NegLev_DBL"], dbl_m["dbl_auprc_be11"], 3),
    ]

    # c1: Precision-Recall
    fs.clean_ax(ax_c1, grid="both")
    for key, lbl, col, lw, ls, stat, _, zo in dbl_specs:
        plot_pr_step(ax_c1, dbl_c[key], color=col, lw=lw, ls=ls, shade=(key == "BiophysSIM_Ext14bp_TScale_DBL"),
                     zorder=zo, label=f"{lbl}: {stat['auprc']:.3f}")
    ax_c1.set_xlim(0.0, 1.01)
    ax_c1.set_ylim(0.0, 1.03)
    ax_c1.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_c1.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax_c1.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_c1.set_xlabel("Recall", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c1.set_ylabel("Precision", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c1.set_title("PR (AUPRC)", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=2.5, loc="left")
    leg_c1 = ax_c1.legend(loc="upper right", fontsize=3.95, handlelength=1.1, handletextpad=0.25, borderaxespad=0.15,
                          frameon=True, facecolor=PAL["white"], edgecolor=PAL["light_grey"], framealpha=0.92)
    leg_c1.get_frame().set_linewidth(0.45)

    # c2: ROC curve
    fs.clean_ax(ax_c2, grid="both")
    ax_c2.plot([0.0, 1.0], [0.0, 1.0], color=PAL["mid_grey"], lw=0.55, linestyle="--", zorder=1)
    for key, lbl, col, lw, ls, stat, _, zo in dbl_specs:
        cd = dbl_c[key]
        ax_c2.plot(cd["fpr"], cd["tpr"], color=col, lw=lw, linestyle=ls, zorder=zo,
                   label=f"{lbl}: {stat['auroc']:.2f}")
    ax_c2.set_xlim(0.0, 1.01)
    ax_c2.set_ylim(0.0, 1.03)
    ax_c2.set_xticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_c2.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"])
    ax_c2.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_c2.set_xlabel("False-positive rate", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c2.set_ylabel("True-positive rate", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c2.set_title("ROC (AUROC)", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=2.5, loc="left")
    leg_c2 = ax_c2.legend(loc="lower right", fontsize=3.95, handlelength=1.1, handletextpad=0.25, borderaxespad=0.15,
                          frameon=True, facecolor=PAL["white"], edgecolor=PAL["light_grey"], framealpha=0.92)
    leg_c2.get_frame().set_linewidth(0.45)

    fs.panel_label(ax_c1, "c", "Donor half-match channel: ThermoSpan vs baselines (180,792 sites)",
                   x_letter=-0.30, y_letter=1.12, x_sub=-0.04, y_sub=1.11)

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
    ax_d.axvspan(-0.18, 0.0, color=PAL["tint_fail"], alpha=0.60, zorder=0)

    for yi, (lbl, b, col) in zip(yd, boot_rows):
        dp = b["delta_auprc_pool"]
        lo, hi = b["ci95_pool"]
        ax_d.plot([lo, hi], [yi, yi], color=col, lw=1.05, zorder=3)
        ax_d.scatter([dp], [yi], s=19, color=col, edgecolor=PAL["white"], lw=0.4, zorder=5)
        sign = "+" if dp >= 0 else ""
        ax_d.text(hi + 0.012, yi, f"{sign}{dp:.3f}", va="center", ha="left",
                  fontsize=4.65, fontweight="bold" if lo > 0 else "normal", color=PAL["ink"])

    ax_d.set_yticks(yd)
    ax_d.set_yticklabels([r[0] for r in boot_rows], fontsize=4.95)
    ax_d.set_xlim(-0.175, 0.525)
    ax_d.set_ylim(-0.6, 5.65)
    ax_d.set_xticks([-0.1, 0.0, 0.1, 0.2, 0.3, 0.4])
    ax_d.set_xlabel("Paired bootstrap ΔAUPRC (95% CI)", fontsize=fs.AXIS_LABEL_FS - 0.2)
    fs.panel_label(ax_d, "d", "Paired ThermoSpan precision gains", x_letter=-0.58, y_letter=1.12, x_sub=-0.40, y_sub=1.11)

    # Canonical §6.4 baked-in legend
    title = "Fig. 5 | Outcome-blind *E. coli* genome-wide off-target ranking and the 14-bp right-arm extension regime split."
    overview = (
        "Evaluated strictly zero-shot across outcome-blind CT-core sequence candidate pools on the *E. coli* BL21(DE3) genome (CP053602.1, 4.56 Mb), "
        "frozen 11-bp ThermoSpan nearly doubles wild-type precision, while a zero-parameter 14-bp analytical extension sharply separates "
        "programmed 7-bp right-target guides from wild-type 4-bp guides."
    )
    panels = [
        (
            "a)",
            "Wild-type IS621 target-channel precision–recall curves across 15,649 CT-core genomic sites within Hamming distance ≤ 4 (162 in-pool and "
            "173 total empirical insertions, predominantly concentrated at native repetitive extragenic palindromic loci). Frozen 11-bp ThermoSpan "
            "achieves AUPRC = 0.850 (0.797 recall-adjusted; 47/50 top hits) versus 0.459 for BridgeEvaluator 11-mer (25/50), 0.448 for mononucleotide "
            "(6/50), 0.353 for unfitted CRISPRoff (1/50) and 0.331 for 14-mer Levenshtein (28/50). Applying the 14-bp extension degrades wild-type "
            "AUPRC to 0.660 (42/50), crossing below the 0.80 retention threshold because native insertions mismatch at unprogrammed positions 12–14."
        ),
        (
            "b)",
            "Programmed target-binding loop precision–recall curves across 149,738 post-correction genomic sites stratified into four 4-bp (left) and "
            "four 7-bp (right) right-target guides. Both ThermoSpan modes (solid slate-blue, 11-bp default; solid sage, opt-in zero-parameter 14-bp "
            "extension) outperform 14-mer Levenshtein, mononucleotide and BridgeEvaluator 11-mer on 4-bp right-target guides (11-bp: 0.148 pooled / "
            "0.238 macro; 14-bp: 0.195 / 0.242 versus 0.095 / 0.105 14-mer Levenshtein and 0.044 / 0.083 BridgeEvaluator) and lead all-eight "
            "macro-averaged precision (0.277 / 0.307 versus 0.165 and 0.117). On 7-bp right-target guides, ThermoSpan 14-bp lifts pooled AUPRC from "
            "0.151 to 0.358 (0.372 macro, AUROC = 0.994), surpassing 14-mer Levenshtein (0.208 pooled / 0.226 macro)."
        ),
        (
            "c)",
            "Decomposed donor-binding loop half-match channel (180,792 sites, 51 in-pool insertions) comparing ThermoSpan modes (solid curves) "
            "against external baselines (dashed/dotted curves) via precision–recall (left) and receiver operating characteristic (right) curves. "
            "Default 11-bp ThermoSpan (AUPRC = 0.049, AUROC = 0.873) is lifted by the zero-parameter 14-bp ThermoSpan extension to 0.079 pooled "
            "(0.135 macro, AUROC = 0.906) using the development donor slope and to 0.146 pooled (0.240 macro, AUROC = 0.919) using the target slope, "
            "matching 14-mer Levenshtein (0.142 pooled, 0.214 macro, AUROC = 0.911)."
        ),
        (
            "d)",
            "Paired site-level bootstrap ΔAUPRC (95% CI) across key genomic contrasts confirming significant precision gains for 11-bp ThermoSpan "
            "over BridgeEvaluator 11-mer (+0.088, 95% CI +0.043 to +0.164), for opt-in 14-bp over 14-mer Levenshtein on 7-bp right-target guides "
            "(+0.150, +0.035 to +0.301) and for 14-bp donor extension over 11-bp (+0.030, +0.011 to +0.059)."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "fig5")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
