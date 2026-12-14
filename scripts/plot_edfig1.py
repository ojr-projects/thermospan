"""Generate Extended Data Fig. 1: Reconstructed development donor replicate QC,
non-outcome split covariate shifts, and matched-size stability diagnostics."""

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


PLAIN_COV_LABELS = {
    "fold_dg_open_both": "177-nt unfolding ΔG",
    "fold_mfe": "177-nt MFE",
    "rloop_dg_rnadna_tot": "RNA:DNA duplex ΔG",
    "rloop_dg_dnadna_tot": "DNA:DNA duplex ΔG",
    "ctrl_gc_all9": "Guide GC content",
    "ctrl_polyA4": "Four-adenosine tract",
}


def load_donor_rep_parity() -> tuple[np.ndarray, np.ndarray] | None:
    rep_path = fs.SCRATCH_DIR / "processed" / "donorscreen_replicates.tsv"
    oof_path = fs.RESULTS_DIR / "donor_dev_v02_oof.tsv"
    if not rep_path.exists() or not oof_path.exists():
        return None
    pub_y = {}
    with open(oof_path, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pub_y[row["id"]] = float(row["y"])
    xs, ys = [], []
    with open(rep_path, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            oid = row["oligo_id"]
            if oid in pub_y:
                xs.append(pub_y[oid])
                ys.append(float(row["y_mean"]))
    return np.asarray(xs, dtype=np.float64), np.asarray(ys, dtype=np.float64)


def count_dev_mm1_families(tsv_path: pathlib.Path) -> int:
    fams = set()
    with open(tsv_path, "r", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if int(row["mm"]) == 1:
                fams.add(row["family_id"])
    return len(fams)


def main() -> None:
    rep_qc = json.loads((fs.RESULTS_DIR / "v01_donor_replicates_qc.json").read_text())
    audit2 = json.loads((fs.RESULTS_DIR / "audit2_val_dev_confirmatory.json").read_text())
    audit3 = json.loads((fs.RESULTS_DIR / "audit3_vault_final_confirmatory.json").read_text())
    power = json.loads((fs.RESULTS_DIR / "v03_shadow_vault_power.json").read_text())

    n_t_dev_mm1_fam = count_dev_mm1_families(fs.RESULTS_DIR / "target_dev_v02_oof.tsv")
    n_d_dev_mm1_fam = count_dev_mm1_families(fs.RESULTS_DIR / "donor_dev_v02_oof.tsv")

    fig = fs.make_figure(plot_height_mm=142.0)

    # Top row: Panel a (a1 parity hexbin + a2 strata reliability bars) | Panel b (Covariate shift: Target & Donor)
    # Bottom row: Panel c (c1 matched-size stability pass rates + c2 single-mismatch family count contrast)
    gs_a = gridspec.GridSpec(1, 2, figure=fig, left=0.068, right=0.500, top=0.900, bottom=0.555, width_ratios=[1.05, 1.0], wspace=0.28)
    gs_b = gridspec.GridSpec(1, 2, figure=fig, left=0.648, right=0.985, top=0.900, bottom=0.555, wspace=0.14)
    gs_c = gridspec.GridSpec(1, 2, figure=fig, left=0.145, right=0.985, top=0.400, bottom=0.075, width_ratios=[1.50, 1.0], wspace=0.28)

    # =========================================================================
    # PANEL A: Donor replicate FASTQ reconstruction QC
    # =========================================================================
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a2 = fig.add_subplot(gs_a[0, 1])

    fs.clean_ax(ax_a1, grid="both")
    pair_xy = load_donor_rep_parity()
    if pair_xy is not None:
        x_pub, y_rec = pair_xy
        hb = ax_a1.hexbin(x_pub, y_rec, gridsize=34, bins="log", cmap=fs.CMAP_PLUM_SEQ, mincnt=1, linewidths=0.15, zorder=2)
    ax_a1.plot([0, 3.6], [0, 3.6], color=PAL["ink"], lw=0.8, linestyle="--", alpha=0.8, zorder=4)
    ax_a1.set_xlim(-0.1, 3.75)
    ax_a1.set_ylim(-0.1, 3.75)
    ax_a1.set_xticks([0, 1, 2, 3])
    ax_a1.set_yticks([0, 1, 2, 3])
    ax_a1.set_xlabel("Published log₁₀(CPM + 1)", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_a1.set_ylabel("Reconstructed mean log₁₀(CPM + 1)", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_a1.text(
        0.04, 0.95,
        f"n = {rep_qc['dev_n']:,} (100% dev.)\nPearson r = {rep_qc['parity_pearson_r']:.3f}\nSpearman ρ = {rep_qc['parity_spearman_rho']:.3f}",
        transform=ax_a1.transAxes, fontsize=4.75, fontweight="bold", color=PAL["ink"], ha="left", va="top",
        bbox=dict(boxstyle="round,pad=0.18", fc=PAL["white"], ec=PAL["donor"], lw=0.55, alpha=0.94),
    )

    # a2: Vertical Cleveland dumbbell from single-rep r12^2 -> 2-rep Spearman-Brown ceiling
    fs.clean_ax(ax_a2, grid="y")
    st_order = [("all", "All"), ("mm0", "Matched"), ("mm1", "Single\nmm."), ("mm2", "Double\nmm.")]
    xs = np.arange(len(st_order)).astype(float)
    r12_vals = [rep_qc["strata"][k]["r2_rep_single"] for k, _ in st_order]
    sb_vals = [rep_qc["strata"][k]["r2_ceil_2rep_sb"] for k, _ in st_order]

    for xi, r12v, sbv in zip(xs, r12_vals, sb_vals):
        ax_a2.plot([xi, xi], [r12v, sbv], color=PAL["donor_light"], lw=2.2, zorder=3)
        ax_a2.text(xi, r12v - 0.032, f"{r12v:.2f}", ha="center", va="top", fontsize=4.5, color=PAL["ink"])
        ax_a2.text(xi, sbv + 0.030, f"{sbv:.2f}", ha="center", va="bottom", fontsize=4.65, fontweight="bold", color=PAL["ink"])

    ax_a2.scatter(xs, r12_vals, s=26, marker="o", color=PAL["white"], edgecolor=PAL["donor"], lw=1.05, zorder=5,
                  label="Single-rep. r²₁₂")
    ax_a2.scatter(xs, sb_vals, s=28, marker="D", color=PAL["donor"], edgecolor=PAL["white"], lw=0.45, zorder=6,
                  label="2-rep. SB ceiling")

    ax_a2.set_xticks(xs)
    ax_a2.set_xticklabels([lbl for _, lbl in st_order], fontsize=5.1)
    ax_a2.set_xlim(-0.55, 3.55)
    ax_a2.set_ylim(0.15, 1.06)
    ax_a2.set_yticks([0.25, 0.50, 0.75, 1.0])
    ax_a2.set_ylabel("Replicate reliability", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_a2.legend(loc="lower left", fontsize=4.5, handletextpad=0.25, borderaxespad=0.15)
    fs.panel_label(ax_a1, "a", "Development donor replicate reconstruction (PRJNA1013328)", x_letter=-0.27, y_letter=1.10, x_sub=-0.04, y_sub=1.09)

    # =========================================================================
    # PANEL B: Non-outcome covariate shifts vs development (Target & Donor)
    # =========================================================================
    ax_bt = fig.add_subplot(gs_b[0, 0])
    ax_bd = fig.add_subplot(gs_b[0, 1])

    cov_keys = ["fold_dg_open_both", "fold_mfe", "rloop_dg_rnadna_tot", "rloop_dg_dnadna_tot", "ctrl_gc_all9", "ctrl_polyA4"]
    yb = np.arange(len(cov_keys))[::-1].astype(float)

    for ax, scr, title, accent in [
        (ax_bt, "target", "Target shifts", PAL["target"]),
        (ax_bd, "donor", "Donor shifts", PAL["donor"]),
    ]:
        fs.clean_ax(ax, grid="x")
        ax.set_title(title, fontsize=6.2, fontweight="bold", color=PAL["ink"], pad=3.0, loc="left")
        ax.axvspan(-0.20, 0.20, color=PAL["neutral_band"], alpha=0.75, zorder=0)
        ax.axvline(0.0, color=PAL["ink"], lw=0.7, linestyle="--", zorder=2)

        c_val = audit2["covariate_shape_shift_vs_dev"][scr]["covariates"]
        c_test = audit3["covariate_shape_shift_vs_dev"][scr]["covariates"]

        for yi, ck in zip(yb, cov_keys):
            s_v = c_val[ck]["smd"]
            s_t = c_test[ck]["smd"]
            ks_v = c_val[ck]["ks_stat"]
            ax.plot([0.0, s_v], [yi + 0.14, yi + 0.14], color=accent, lw=1.2, alpha=0.6, zorder=3)
            ax.scatter([s_v], [yi + 0.14], s=18, marker="s", color=PAL["white"], edgecolor=accent, lw=0.95, zorder=5,
                       label="Val. vs dev." if yi == 5 else None)
            ax.plot([0.0, s_t], [yi - 0.14, yi - 0.14], color=accent, lw=1.3, zorder=3)
            ax.scatter([s_t], [yi - 0.14], s=20, marker="^", color=accent, edgecolor=PAL["white"], lw=0.35, zorder=5,
                       label="Test vs dev." if yi == 5 else None)

            if scr == "donor" and ck in ("rloop_dg_rnadna_tot", "ctrl_gc_all9"):
                sign = "+" if s_v > 0 else ""
                x_lbl = -0.80 if s_v < 0 else 0.80
                ax.text(x_lbl, yi + 0.34, f"{sign}{s_v:.2f} (KS {ks_v:.2f})",
                        ha="left" if s_v < 0 else "right", va="bottom",
                        fontsize=4.2, fontweight="bold", color=PAL["ink"])

        ax.set_yticks(yb)
        if scr == "target":
            ax.set_yticklabels([PLAIN_COV_LABELS[k] for k in cov_keys], fontsize=4.95)
        else:
            ax.set_yticklabels([])
            ax.legend(loc="lower right", fontsize=4.5, handletextpad=0.2, borderaxespad=0.12)
        ax.set_xlim(-0.85, 0.85)
        ax.set_ylim(-0.6, 5.75)
        ax.set_xticks([-0.5, 0.0, 0.5])

    fig.text(0.825, 0.503, "Standardised mean difference vs development",
             fontsize=fs.AXIS_LABEL_FS - 0.25, color=PAL["ink"], ha="center", va="bottom")
    fs.panel_label(ax_bt, "b", "Non-outcome split covariate shifts", x_letter=-0.92, y_letter=1.10, x_sub=-0.54, y_sub=1.09)

    # =========================================================================
    # PANEL C: Matched-size family-subsampled stability & family-count anatomy
    # =========================================================================
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1])

    fs.clean_ax(ax_c1, grid="x")
    bat_b = power["battery_B_matchedN10_summary"]
    bat_c_t = power["battery_C_oof90_matched_families"]["oof90_val_dev_matched_family_subsamples"]["target"]
    bat_c_d = power["battery_C_oof90_matched_families"]["oof90_val_dev_matched_family_subsamples"]["donor"]

    ep_rows = [
        ("Target matched\nvs mononuc.", bat_c_t["E1_ci_pass_rate"] * 100.0, bat_b["E1_target_mm0"]["pass"] * 10.0, PAL["target"]),
        ("Target single mm.\nvs trees", bat_c_t["E2_joint_ci_pass_rate"] * 100.0, bat_b["E2_target_mm1"]["pass"] * 10.0, PAL["target"]),
        ("Donor matched\nvs mononuc.", bat_c_d["E3_ci_pass_rate"] * 100.0, bat_b["E3_donor_mm0"]["pass"] * 10.0, PAL["donor"]),
        ("Donor single mm.\nnon-inferiority", bat_c_d["E4_joint_ci_pass_rate"] * 100.0, bat_b["E4_donor_mm1_noninf"]["pass"] * 10.0, PAL["donor"]),
        ("Target overall\nvs trees", bat_c_t["E5_vs_GBDT_ci_pass_rate"] * 100.0, bat_b["E5_target_all_vs_gbdt_ctrl"]["pass"] * 10.0, PAL["hero_ext14"]),
    ]

    # c1: Paired recovery dumbbell / arrow plot (half-sample -> full-dev. matched-size resamples)
    yc = np.arange(len(ep_rows))[::-1].astype(float)
    ax_c1.axvline(80.0, color=PAL["ink"], lw=0.8, linestyle="--", zorder=2)
    for yi, (lbl, full_rate, half_rate, col) in zip(yc, ep_rows):
        if half_rate < full_rate - 0.5:
            ax_c1.annotate(
                "", xy=(full_rate - 1.5, yi), xytext=(half_rate + 1.5, yi),
                arrowprops=dict(arrowstyle="-|>,head_width=0.14,head_length=0.22", color=col, lw=1.55, alpha=0.88),
                zorder=3,
            )
            ax_c1.scatter([half_rate], [yi], s=26, marker="o", color=PAL["white"], edgecolor=col, lw=1.05, zorder=5,
                          label="Half-sample refitted folds (10×)" if yi == 4 else None)
            ax_c1.scatter([full_rate], [yi], s=32, marker="o", color=col, edgecolor=PAL["white"], lw=0.55, zorder=6,
                          label="Full-dev. matched-size resamples" if yi == 4 else None)
            ax_c1.text(half_rate - 2.5, yi, f"{half_rate:.0f}%", va="center", ha="right", fontsize=4.65, color=PAL["ink"])
            ax_c1.text(full_rate + 2.5, yi, f"{full_rate:.0f}%", va="center", ha="left", fontsize=4.8, fontweight="bold", color=PAL["ink"])
        else:
            ax_c1.scatter([half_rate], [yi], s=38, marker="o", color=PAL["white"], edgecolor=col, lw=1.15, zorder=5,
                          label="Half-sample refitted folds (10×)" if yi == 4 else None)
            ax_c1.scatter([full_rate], [yi], s=22, marker="o", color=col, edgecolor=PAL["white"], lw=0.4, zorder=6,
                          label="Full-dev. matched-size resamples" if yi == 4 else None)
            ax_c1.text(full_rate + 2.8, yi, f"{full_rate:.0f}% (both)", va="center", ha="left", fontsize=4.7, fontweight="bold", color=PAL["ink"])

    ax_c1.annotate(
        "~26 half-sample\nDonor mm. families",
        xy=(50.0, 0.85), xytext=(24.0, 1.0),
        fontsize=4.4, fontstyle="italic", color=PAL["ink"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.14", fc=PAL["white"], ec=PAL["donor"], lw=0.55),
        arrowprops=dict(arrowstyle="->", color=PAL["donor"], lw=0.6),
    )
    ax_c1.text(81.5, -0.48, "80% target", fontsize=4.5, color=PAL["ink"], ha="left", va="bottom")
    ax_c1.set_yticks(yc)
    ax_c1.set_yticklabels([r[0] for r in ep_rows], fontsize=5.0)
    ax_c1.set_xlim(0.0, 122.0)
    ax_c1.set_ylim(-0.62, 4.65)
    ax_c1.set_xticks([0, 20, 40, 60, 80, 100])
    ax_c1.set_xlabel("Matched-size stability pass rate (%)", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c1.legend(loc="lower center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=4.65, handletextpad=0.3, columnspacing=0.8, borderaxespad=0.1)

    # c2: Log-scale connected trajectory of independent single-mismatch family counts
    fs.clean_ax(ax_c2, grid="y")
    t_fams = [n_t_dev_mm1_fam, audit2["screens"]["target"]["n_mm1_families"], audit3["screens"]["target"]["n_mm1_families"]]
    d_fams = [n_d_dev_mm1_fam, audit2["screens"]["donor"]["n_mm1_families"], audit3["screens"]["donor"]["n_mm1_families"]]
    xf = np.arange(3)
    ax_c2.fill_between(xf, d_fams, t_fams, color=PAL["hero_light"], alpha=0.13, zorder=1)
    ax_c2.plot(xf, t_fams, "-o", color=PAL["target"], lw=1.75, ms=5.0, markeredgecolor=PAL["white"], markeredgewidth=0.5,
               label="Target single mm.", zorder=4)
    ax_c2.plot(xf, d_fams, "-s", color=PAL["donor"], lw=1.75, ms=4.8, markeredgecolor=PAL["white"], markeredgewidth=0.5,
               label="Donor single mm.", zorder=4)
    for i in range(3):
        ax_c2.text(xf[i], t_fams[i] * 1.15, f"{t_fams[i]}", ha="center", va="bottom", fontsize=4.85, fontweight="bold", color=PAL["ink"])
        ax_c2.text(xf[i], d_fams[i] * 0.84, f"{d_fams[i]}", ha="center", va="top", fontsize=4.85, fontweight="bold", color=PAL["ink"])
    ax_c2.text(1.0, 95.0, "~10×–13× fewer\nDonor families", ha="center", va="center", fontsize=4.5, fontstyle="italic", color=PAL["ink"])
    ax_c2.set_yscale("log")
    ax_c2.set_xticks(xf)
    ax_c2.set_xticklabels(["Development", "Validation", "Test"], fontsize=5.4)
    ax_c2.set_xlim(-0.28, 2.28)
    ax_c2.set_ylim(12, 1100)
    ax_c2.set_yticks([20, 50, 100, 250, 500])
    import matplotlib.ticker as mticker
    ax_c2.yaxis.set_major_formatter(mticker.ScalarFormatter())
    ax_c2.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax_c2.set_ylabel("Independent single-mm. families", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c2.set_xlabel("Partition", fontsize=fs.AXIS_LABEL_FS - 0.15)
    ax_c2.legend(loc="upper right", fontsize=4.75, handlelength=1.8, handletextpad=0.45, borderaxespad=0.15)

    fs.panel_label(ax_c1, "c", "Matched-size family-subsampled stability diagnostics and cluster counts", x_letter=-0.27, y_letter=1.15, x_sub=-0.10, y_sub=1.14)

    # Canonical §6.4 baked-in legend
    title = "Extended Data Fig. 1 | Reconstructed donor replicate quality control, split covariate shifts and family-subsampled stability."
    overview = (
        "Raw sequencing reconstruction establishes development-set donor replicate noise floors, while non-outcome covariate diagnostics and "
        "matched-size family resamples verify generalisation across natural sequence-family shifts and clarify donor single-mismatch cluster power."
    )
    panels = [
        (
            "a)",
            "Development-set donor replicate reconstruction from raw sequencing reads (PRJNA1013328, exact 12-nt right-donor-guide anchor; "
            "*n* = 10,603 pairs, 100% development coverage). Left: log-density hexbin comparing reconstructed two-replicate means against published "
            "aggregate counts (Pearson *r* = 0.960, Spearman *ρ* = 0.869). Right: Cleveland dumbbell span from single-replicate pairwise *r*²₁₂ "
            "(open circles) up to two-replicate Spearman–Brown reliability ceilings (filled diamonds) across all oligos, matched guides, single "
            "mismatches and double mismatches."
        ),
        (
            "b)",
            "Non-outcome covariate shifts comparing frozen validation (open squares) and frozen test (filled triangles) partitions against the "
            "development set across six structural and thermodynamic features for Target (left) and Donor (right), quantified by standardised mean "
            "difference (shaded band marks ±0.20). Donor validation exhibits a large natural family-split shift in RNA:DNA duplex stability (−0.48, "
            "Kolmogorov–Smirnov statistic 0.21) and guide GC content (+0.42, Kolmogorov–Smirnov statistic 0.15) across which the frozen ThermoSpan "
            "model generalised cleanly."
        ),
        (
            "c)",
            "Left: paired recovery dumbbell plot of matched-size family-subsampled stability pass rates across primary endpoints from half-sample "
            "refitted folds (open circles; 100% on matched and overall endpoints, attenuating to 70% on Target single mismatches and 50% on Donor "
            "single mismatches) to full development training scale (filled circles; 95%–100% across all endpoints). Right: log-scale trajectory of "
            "independent single-mismatch sequence family counts across partitions (Target: 574 development, 273 validation, 269 test; Donor: 52 "
            "development, 21 validation, 27 test), showing why halving development training reduces Donor single-mismatch diversity to roughly 26 families."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels)
    png_path, pdf_path = fs.save_figure(fig, "edfig1")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
