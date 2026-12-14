"""Generate Extended Data Fig. 2: Per-construct E. coli off-target precision (pre/post
4-bp on-target fix), Guo et al. (2026) stem trimming, and human enIS621 scope boundary."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib.gridspec as gridspec
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def pretty_construct(name: str) -> str:
    """Convert raw construct string into plain scientific English with zero underscores."""
    # e.g. bridge_RNA_1-4bp-RTG_D-WT -> Guide 1 (4-bp)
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

    fig = fs.make_figure(plot_height_mm=150.0)

    # Top row: Panel a1 (8-construct TBL + DBL AUPRC) | Panel a2 (Before vs after on-target exclusion fix)
    # Bottom row: Panel b (Guo stem-trimming fold changes) | Panel c (Human n=8 heatmap + OXA1L AUROC)
    gs_a = gridspec.GridSpec(1, 2, figure=fig, left=0.068, right=0.985, top=0.905, bottom=0.565, width_ratios=[2.35, 1.0], wspace=0.22)
    gs_b = gridspec.GridSpec(1, 1, figure=fig, left=0.125, right=0.455, top=0.425, bottom=0.075)
    gs_c = gridspec.GridSpec(1, 2, figure=fig, left=0.585, right=0.985, top=0.425, bottom=0.075, width_ratios=[1.40, 0.85], wspace=0.50)

    # =========================================================================
    # PANEL A: Per-construct E. coli AUPRC (all 8) + Pre- vs Post-fix comparison
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    fs.clean_ax(ax_a1, grid="y")
    per_c = p2a["p2a_fixed_all8"]["per_construct"]
    # Order cleanly: all four 4-bp guides then all four 7-bp guides so regime contrast pops
    ordered = [r for r in per_c if r["rtg_type"] == "4bp-RTG"] + [r for r in per_c if r["rtg_type"] == "7bp-RTG"]

    xc = np.arange(len(ordered)).astype(float)
    bw = 0.19
    offs = [-1.5 * bw, -0.5 * bw, 0.5 * bw, 1.5 * bw]
    m_specs = [
        ("BridgeEval. 11-mer", "tbl_auprc_be11", PAL["be"]),
        ("14-mer Levenshtein", "tbl_auprc_full14", PAL["full14"]),
        ("Biophysical 11-bp", "tbl_auprc_hero11", PAL["hero"]),
        ("Opt-in 14-bp ext.", "tbl_auprc_hero14_ext", PAL["hero_ext14"]),
    ]

    # Regime divider between 4-bp (0..3) and 7-bp (4..7)
    ax_a1.axvspan(3.5, 7.6, color="#E8F8F2", alpha=0.32, zorder=0)
    ax_a1.axvline(3.5, color=PAL["muted"], lw=0.75, linestyle="--", zorder=1)

    for mi, (lbl, key, col) in enumerate(m_specs):
        vals = [r[key] for r in ordered]
        ax_a1.bar(xc + offs[mi], vals, width=bw * 0.88, color=col, alpha=0.86, edgecolor=PAL["ink"], lw=0.38, label=lbl, zorder=3)

    # Also overlay DBL 14-bp target-slope AUPRC as purple open triangles for complete dual-channel transparency
    dbl_vals = [r["dbl_auprc_hero14_tscale"] for r in ordered]
    ax_a1.scatter(xc + 0.0, dbl_vals, s=20, marker="^", color=PAL["white"], edgecolor=PAL["donor"], lw=0.95,
                  label="Donor channel (14-bp T-slope)", zorder=6)

    ax_a1.text(1.5, 0.59, "4-bp right-target guides", ha="center", va="top", fontsize=5.2, fontweight="bold", color=PAL["hero"])
    ax_a1.text(5.5, 0.59, "7-bp right-target guides", ha="center", va="top", fontsize=5.2, fontweight="bold", color=PAL["hero_ext14"])

    ax_a1.set_xticks(xc)
    ax_a1.set_xticklabels([pretty_construct(r["construct"]) for r in ordered], fontsize=5.0)
    ax_a1.set_xlim(-0.55, 7.55)
    ax_a1.set_ylim(0.0, 0.63)
    ax_a1.set_ylabel("Per-construct AUPRC", fontsize=fs.AXIS_LABEL_FS - 0.1)
    ax_a1.legend(loc="upper left", bbox_to_anchor=(0.0, 0.91), ncol=2, fontsize=4.55, handlelength=1.0, columnspacing=0.6, borderaxespad=0.15)

    # a2: Pre- vs Post-4-bp on-target exclusion fix
    fs.clean_ax(ax_a2, grid="y")
    bug = p2a["t11_d8_bug_comparison"]["v03_buggy_all8"]
    fix = p2a["t11_d8_bug_comparison"]["p2a_fixed_all8"]

    fix_items = [
        ("11-bp\npooled", bug["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"], fix["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"], PAL["hero"]),
        ("11-bp\nmacro", bug["tbl_macro_per_construct"]["tbl_auprc_hero11"], fix["tbl_macro_per_construct"]["tbl_auprc_hero11"], PAL["hero"]),
        ("14-bp\npooled", bug["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"], fix["tbl_pooled"]["BiophysSIM_Ext14bp_TBL"]["auprc"], PAL["hero_ext14"]),
        ("14-bp\nmacro", bug["tbl_macro_per_construct"]["tbl_auprc_hero14_ext"], fix["tbl_macro_per_construct"]["tbl_auprc_hero14_ext"], PAL["hero_ext14"]),
    ]
    xf = np.arange(len(fix_items)).astype(float)
    wf = 0.34
    for xi, (lbl, v_pre, v_post, col) in zip(xf, fix_items):
        ax_a2.bar(xi - wf / 2, v_pre, width=wf, color=col, alpha=0.35, edgecolor=col, lw=0.6, label="Before fix (4 leaked)" if xi == 0 else None, zorder=3)
        ax_a2.bar(xi + wf / 2, v_post, width=wf, color=col, alpha=0.88, edgecolor=PAL["ink"], lw=0.4, label="After fix (0 leaked)" if xi == 0 else None, zorder=3)
        ax_a2.text(xi + wf / 2 + 0.03, v_post + 0.012, f"{v_post:.3f}", ha="center", va="bottom", fontsize=4.45, fontweight="bold", color=col)
        ax_a2.text(xi - wf / 2 - 0.05, v_pre + 0.012, f"{v_pre:.3f}", ha="center", va="bottom", fontsize=4.15, color=PAL["muted"])

    ax_a2.set_xticks(xf)
    ax_a2.set_xticklabels([x[0] for x in fix_items], fontsize=4.95)
    ax_a2.set_ylim(0.0, 0.39)
    ax_a2.set_ylabel("All-8 target AUPRC", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_a2.set_title("On-target exclusion fix", fontsize=5.8, fontstyle="italic", color=PAL["ink"], pad=2.5, loc="left")
    ax_a2.legend(loc="upper left", fontsize=4.5, handlelength=0.95, borderaxespad=0.12)

    fs.panel_label(ax_a1, "a", "Per-construct E. coli off-target precision and on-target exclusion correction", x_letter=-0.11, y_letter=1.08, x_sub=-0.02, y_sub=1.07)

    # =========================================================================
    # PANEL B: Guo et al. (2026) MOESM11 stem-trimming fold changes
    # =========================================================================
    ax_b = fig.add_subplot(gs_b[0, 0])
    fs.clean_ax(ax_b, grid="x")

    stems = mech["guo2026_post_csy4_split_check"]["moesm11_fig1i_stem_trim"]
    yb = np.arange(len(stems))[::-1].astype(float)
    ax_b.axvline(1.0, color=PAL["ink"], lw=0.75, linestyle="--", zorder=2)

    for yi, row in zip(yb, stems):
        vname = row["variant"].replace("-", " ")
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
        ax_b.barh(yi, mfc, height=0.64, color=col, alpha=0.84, edgecolor=PAL["ink"], lw=0.38, zorder=3)
        ax_b.scatter(reps, [yi] * len(reps), s=10, color=PAL["white"], edgecolor=PAL["ink"], lw=0.5, zorder=5)
        if row["variant"] in ("Delete-2bp", "Retain-6bp", "Retain-2bp", "Delete-R2-2bp"):
            ax_b.text(max(reps) + 0.08, yi, f"{mfc:.2f}×", va="center", ha="left", fontsize=4.65,
                      fontweight="bold" if row["variant"] == "Delete-2bp" else "normal", color=col)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r["variant"].replace("-", " ") for r in stems], fontsize=4.95)
    ax_b.set_xlim(0.0, 3.35)
    ax_b.set_ylim(-0.6, len(stems) - 0.35)
    ax_b.set_xlabel("Relative activity fold change vs wild type", fontsize=fs.AXIS_LABEL_FS - 0.15)
    fs.panel_label(ax_b, "b", "Stem-trimming fold changes (Guo et al. 2026)", x_letter=-0.38, y_letter=1.08, x_sub=-0.20, y_sub=1.07)

    # =========================================================================
    # PANEL C: Human endogenous enIS621 (n = 8) boundary & OXA1L GUIDE-seq
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    hum = v03["human_enis621_guo2026_validation"]
    n8_rows = hum["endogenous_human_loci_transfer_boundary_n8"]

    # Build 6 conditions x 4 columns: [Biophys Fig2d, Biophys Fig2f, Mono Fig2d, Mono Fig2f]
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

    im = ax_c1.imshow(mat, cmap="RdBu_r", vmin=-0.85, vmax=0.85, aspect="auto")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_col = PAL["white"] if abs(val) > 0.50 else PAL["ink"]
            sign = "+" if val > 0 else ""
            ax_c1.text(j, i, f"{sign}{val:.2f}", ha="center", va="center", fontsize=4.75,
                       fontweight="bold" if abs(val) > 0.50 else "normal", color=txt_col)
    ax_c1.axvline(1.5, color=PAL["ink"], lw=0.9)
    ax_c1.set_xticks([0, 1, 2, 3])
    ax_c1.set_xticklabels(["Biophys.\nAssay 1", "Biophys.\nAssay 2", "Mononuc.\nAssay 1", "Mononuc.\nAssay 2"], fontsize=4.65)
    ax_c1.set_yticks(range(len(cond_order)))
    ax_c1.set_yticklabels([lbl for _, lbl in cond_order], fontsize=4.95)
    for sp in ("top", "right", "bottom", "left"):
        ax_c1.spines[sp].set_visible(True)
        ax_c1.spines[sp].set_linewidth(0.55)
        ax_c1.spines[sp].set_color(PAL["ink"])
    ax_c1.set_title("Human loci Spearman ρ (n = 8)", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")
    ax_c1.text(0.5, -0.20, "*177-nt core proxy for 280-nt split scaffold", transform=ax_c1.transAxes,
               fontsize=4.35, fontstyle="italic", color=PAL["muted"], ha="center", va="top")

    # c2: OXA1L GUIDE-seq AUROC with honest no-CT-enrichment caveat
    fs.clean_ax(ax_c2, grid="y")
    oxa_items = [
        ("Target\n(n = 11)", hum["oxa1l_guideseq_tbrna_target_hero"]["auroc_vs_nobrna"], PAL["target"]),
        ("Donor\n(n = 17)", hum["oxa1l_guideseq_tebrna_donor_hero"]["auroc_vs_nobrna"], PAL["donor"]),
        ("Pooled\n(n = 28)", hum["oxa1l_guideseq_pooled_matched_channel"]["auroc_vs_nobrna"], PAL["slate"]),
    ]
    xo = np.arange(len(oxa_items))
    ax_c2.axhline(0.50, color=PAL["fail"], lw=0.8, linestyle="--", zorder=2)
    for xi, (lbl, au, col) in zip(xo, oxa_items):
        ax_c2.bar(xi, au, width=0.58, color=col, alpha=0.84, edgecolor=PAL["ink"], lw=0.4, zorder=3)
        ax_c2.text(xi, au + 0.02, f"{au:.3f}", ha="center", va="bottom", fontsize=4.75, fontweight="bold", color=col)
    ax_c2.text(1.0, 0.94, "No CT-core motif\nenrichment above\nno-guide control", ha="center", va="top",
               fontsize=4.35, fontstyle="italic", color=PAL["muted"],
               bbox=dict(boxstyle="round,pad=0.14", fc="#F8FAFC", ec=PAL["light_grey"], lw=0.4))
    ax_c2.set_xticks(xo)
    ax_c2.set_xticklabels([x[0] for x in oxa_items], fontsize=4.8)
    ax_c2.set_ylim(0.0, 1.02)
    ax_c2.set_yticks([0.0, 0.25, 0.50, 0.75, 1.0])
    ax_c2.set_ylabel("OXA1L GUIDE-seq AUROC", fontsize=fs.AXIS_LABEL_FS - 0.3)
    ax_c2.set_title("OXA1L boundary", fontsize=5.6, fontstyle="italic", color=PAL["ink"], pad=3.0, loc="left")

    fs.panel_label(ax_c1, "c", "Human chromosomal enIS621 transfer boundary", x_letter=-0.42, y_letter=1.10, x_sub=-0.20, y_sub=1.09)

    # Canonical §6.4 baked-in legend
    title = "Extended Data Fig. 2 | Per-construct *E. coli* precision, stem trimming and human chromosomal transfer boundaries."
    overview = (
        "Per-construct *E. coli* breakdowns verify consistent biophysical gains across individual 4-bp and 7-bp right-target guides "
        "before and after correcting intended on-target exclusion, whereas mammalian chromosomal datasets delineate explicit out-of-regime limits."
    )
    panels = [
        (
            "a)",
            "Left: per-construct target-channel AUPRC across all eight programmed *E. coli* constructs (four 4-bp and four 7-bp right-target guides) "
            "comparing BridgeEvaluator 11-mer (plum), 14-mer Levenshtein (amber), default 11-bp biophysical scoring (blue) and the opt-in 14-bp "
            "extension (emerald); open purple triangles overlay per-construct donor-channel AUPRC under 14-bp target-slope scaling. Right: all-eight "
            "pooled and macro-averaged target-channel AUPRC before (light bars) versus after (dark bars) fixing intended on-target exclusion for "
            "4-bp right-target constructs (removing four leaked on-target rows lifts 11-bp pooled AUPRC from 0.129 to 0.143 and macro AUPRC from "
            "0.245 to 0.277)."
        ),
        (
            "b)",
            "Relative recombination fold changes (mean bars with three individual replicate dots) across stem-trimming variants reported by "
            "Guo et al. (2026) relative to wild type (dashed vertical line at 1.0), peaking at 2.64-fold for Delete 2 bp."
        ),
        (
            "c)",
            "Left: Spearman rank correlation matrix across eight endogenous human chromosomal loci (*n* = 8, severely underpowered) comparing "
            "wild-type IS621 and engineered cationic enIS621 recombinases across intact and 280-nt split scaffolds (tbRNA and tebRNA proxied via "
            "177-nt cores) across two independent assays (Guo et al. 2026 Fig. 2d and Fig. 2f; *ρ* = −0.69 to +0.14), confirming absence of "
            "zero-shot bacterial-to-human transfer. Right: OXA1L GUIDE-seq AUROC versus no-guide controls (0.657 Target, 0.571 Donor, 0.607 pooled; "
            "dashed line marks 0.50 chance), noting that Guo et al. demonstrated OXA1L GUIDE-seq lacked CT-core enrichment above no-guide background."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "edfig2")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
