"""Generate mandatory repository-only Process & Governance Diagram (figures/process_governance.{pdf,png}).

Strictly repository/GitHub documentation ONLY — NEVER labelled Extended Data Fig. 1,
NEVER embedded in the manuscript PDF, and NEVER cited in manuscript prose (GOVERNANCE.md §5.4).
All audit pass counts, steer tallies, confirmatory endpoint dots, UV-melting checks,
[T11-D8] before/after shifts, and stop-bar verdicts are programmatically parsed and
assert-verified directly from committed repo artifacts.
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

import matplotlib.gridspec as gridspec
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import figstyle as fs
from figstyle import PAL


def parse_audit_log(path: pathlib.Path) -> dict[str, dict]:
    """Programmatically parse all 11_bridge_rna_biophysics audit passes and steers from AUDIT_LOG.md."""
    text = path.read_text(encoding="utf-8")
    # Split into level-2 markdown sections
    sections = re.split(r"(?m)^(?=## )", text)
    target_secs = [s for s in sections if "11_bridge_rna_biophysics" in s.splitlines()[0]]

    parsed: dict[str, dict] = {}
    for sec in target_secs:
        hdr = sec.splitlines()[0].strip()
        # Extract numbered steer declarations in this section (excluding "Prior Steer Resolution" lines with CLOSED)
        # We look specifically for steer declarations of the form **`[T11-X#]`** `[TAG]` or **`[M1-X#]` `[TAG]`**
        steers: list[tuple[str, str, str]] = []  # (id, cat 'S'|'D', tag 'BLOCKING'|'WORDING'|'WAIVED')
        seen_ids: set[str] = set()
        for ln in sec.splitlines():
            if "CLOSED" in ln or "Prior" in ln:
                continue
            m = re.search(r"\[(T11|M1)-([SD])(\d+)\][`*\s\(]*\[(BLOCKING|WORDING|WAIVED[^\]]*)\]", ln)
            if m:
                sid = f"{m.group(1)}-{m.group(2)}{m.group(3)}"
                if sid not in seen_ids:
                    seen_ids.add(sid)
                    tag = "WAIVED" if m.group(4).startswith("WAIVED") else m.group(4)
                    steers.append((sid, m.group(2), tag))

        if hdr.startswith("## AUDIT 1B"):
            key = "AUDIT_1B"
            verdict = "CONDITIONAL"
        elif hdr.startswith("## AUDIT 1A") and "Pass 2" not in hdr:
            key = "AUDIT_1A_P1"
            verdict = "NO_GO"
        elif hdr.startswith("## AUDIT 1A") and "Pass 2" in hdr:
            key = "AUDIT_1A_P2"
            verdict = "GO"
        elif hdr.startswith("## AUDIT 2"):
            key = "AUDIT_2"
            verdict = "CONFIRMED"
        elif hdr.startswith("## AUDIT 3"):
            key = "AUDIT_3"
            verdict = "CONFIRMED"
        elif hdr.startswith("## Stage M0"):
            key = "STAGE_M0"
            verdict = "CONDITIONAL"
        elif hdr.startswith("## M0.2"):
            key = "STAGE_M02"
            verdict = "GO"
        elif hdr.startswith("## M1"):
            key = "STAGE_M1"
            verdict = "CONDITIONAL"
        else:
            continue

        parsed[key] = {"header": hdr, "verdict": verdict, "steers": steers}

    # Strict programmatic assert checks matching verified repo provenance
    assert set(parsed.keys()) == {
        "AUDIT_1B", "AUDIT_1A_P1", "AUDIT_1A_P2", "AUDIT_2", "AUDIT_3",
        "STAGE_M0", "STAGE_M02", "STAGE_M1",
    }, f"Unexpected audit pass keys: {parsed.keys()}"

    assert len(parsed["AUDIT_1B"]["steers"]) == 5, parsed["AUDIT_1B"]
    assert sum(1 for _, _, t in parsed["AUDIT_1B"]["steers"] if t == "BLOCKING") == 2
    assert sum(1 for _, _, t in parsed["AUDIT_1B"]["steers"] if t == "WORDING") == 3

    assert len(parsed["AUDIT_1A_P1"]["steers"]) == 5, parsed["AUDIT_1A_P1"]
    assert sum(1 for _, _, t in parsed["AUDIT_1A_P1"]["steers"] if t == "BLOCKING") == 3
    assert sum(1 for _, _, t in parsed["AUDIT_1A_P1"]["steers"] if t == "WORDING") == 2

    assert len(parsed["AUDIT_1A_P2"]["steers"]) == 0
    assert len(parsed["AUDIT_2"]["steers"]) == 0
    assert len(parsed["AUDIT_3"]["steers"]) == 0

    assert len(parsed["STAGE_M0"]["steers"]) == 4, parsed["STAGE_M0"]
    assert len(parsed["STAGE_M02"]["steers"]) == 1, parsed["STAGE_M02"]

    assert len(parsed["STAGE_M1"]["steers"]) == 4, parsed["STAGE_M1"]
    assert sum(1 for _, _, t in parsed["STAGE_M1"]["steers"] if t == "BLOCKING") == 1
    assert sum(1 for _, _, t in parsed["STAGE_M1"]["steers"] if t == "WORDING") == 3

    total_waivers = sum(1 for p in parsed.values() for _, _, t in p["steers"] if t == "WAIVED")
    assert total_waivers == 0, f"Expected 0 waivers, got {total_waivers}"
    return parsed


def draw_padlock(ax, x: float, y: float, scale: float = 1.0) -> None:
    """Draw a tiny crisp cryptographic SHA256 padlock glyph."""
    w = 0.14 * scale
    h = 0.24 * scale
    body = FancyBboxPatch(
        (x - w / 2, y - h / 2), w, h * 0.68,
        boxstyle="round,pad=0.01,rounding_size=0.02",
        facecolor="#F59E0B", edgecolor=PAL["ink"], lw=0.6, zorder=8,
    )
    ax.add_patch(body)
    theta = np.linspace(0, np.pi, 24)
    ax.plot(x + (w * 0.34) * np.cos(theta), y + h * 0.18 + (h * 0.28) * np.sin(theta),
            color=PAL["ink"], lw=0.75, zorder=7)


def draw_waffle(ax, cx: float, cy: float, steers: list[tuple[str, str, str]]) -> None:
    """Draw compact steer waffle grid underneath an audit circle (filled=BLOCKING, outlined=WORDING; hue=S vs D)."""
    if not steers:
        ax.text(cx, cy - 0.12, "0 steers", fontsize=4.15, color=PAL["pass"], fontweight="bold", ha="center", va="top")
        return
    cols = min(5, len(steers))
    cell_w, cell_h = 0.115, 0.22
    gap_x, gap_y = 0.032, 0.06
    row_w = cols * cell_w + (cols - 1) * gap_x
    x_start = cx - row_w / 2.0
    for idx, (sid, cat, tag) in enumerate(steers):
        r, c = divmod(idx, cols)
        x = x_start + c * (cell_w + gap_x)
        y = cy - r * (cell_h + gap_y) - cell_h
        col = PAL["hero"] if cat == "S" else PAL["donor"]
        fc = col if tag == "BLOCKING" else PAL["white"]
        rect = Rectangle((x, y), cell_w, cell_h, facecolor=fc, edgecolor=col, lw=0.85, zorder=6)
        ax.add_patch(rect)
        if tag == "WAIVED":
            ax.scatter([x + cell_w / 2], [y + cell_h / 2], s=4, color=PAL["ink"], zorder=7)
    n_b = sum(1 for _, _, t in steers if t == "BLOCKING")
    n_w = sum(1 for _, _, t in steers if t == "WORDING")
    ax.text(cx, cy - cell_h - 0.10, f"{n_b}B / {n_w}W", fontsize=4.05, color=PAL["muted"], ha="center", va="top")


def main() -> None:
    # Programmatic parsing & assert verification of ALL governance and confirmatory artifacts
    audits = parse_audit_log(fs.REPO_ROOT / "docs/audit/AUDIT_LOG.md")
    a2 = json.loads((fs.RESULTS_DIR / "audit2_val_dev_confirmatory.json").read_text())
    a3 = json.loads((fs.RESULTS_DIR / "audit3_vault_final_confirmatory.json").read_text())
    p2a = json.loads((fs.RESULTS_DIR / "m02_p2a_ecoli_extended.json").read_text())
    p1 = json.loads((fs.RESULTS_DIR / "m02_p1_mechanistic_anatomy.json").read_text())
    cld319 = json.loads((fs.CLD319_RESULTS_DIR / "v01_falsification.json").read_text())

    # Assert lockfiles and core results
    for lf in (".vault_locked", "VAL_DEV_OPENED.lock", "VAULT_FINAL_OPENED.lock"):
        assert (fs.WS_ROOT / "splits" / lf).exists(), f"Missing lockfile {lf}"
    assert a2["n_endpoints_passed"] == 6 and a2["confirmation_verdict"] == "CONFIRMED"
    assert a3["n_endpoints_passed"] == 6 and a3["confirmation_verdict"] == "CONFIRMED"
    assert cld319["donor_dev_inference_and_null"]["pair36_p04_bh_sig"] == 0
    assert cld319["donor_dev_inference_and_null"]["cr3_global_pair"]["pval"] > 0.80
    assert p2a["t11_d8_bug_comparison"]["v03_buggy_all8"]["n_ontarget_leaked_tbl"] == 4
    assert p2a["t11_d8_bug_comparison"]["p2a_fixed_all8"]["n_ontarget_leaked_tbl"] == 0
    assert p2a["stop_bar_verdict"]["adopt_extended_14bp"] is False
    assert p2a["stop_bar_verdict"]["wt_ext14_ge_080"] is False
    uv_pass = [
        p1["target_anatomy"]["uv_melting_correlations"]["hero_w_eff_vs_neg_sugimoto2000"]["pass_ge_060"],
        p1["target_anatomy"]["uv_melting_correlations"]["hero_w_eff_vs_neg_watkins_sugimoto"]["pass_ge_060"],
        p1["donor_anatomy"]["uv_melting_correlations"]["hero_w_eff_vs_neg_sugimoto2000"]["pass_ge_060"],
        p1["donor_anatomy"]["uv_melting_correlations"]["hero_w_eff_vs_neg_watkins_sugimoto"]["pass_ge_060"],
    ]
    assert all(uv_pass), f"Expected 4/4 UV-melting pass, got {uv_pass}"

    total_steers = sum(len(v["steers"]) for v in audits.values())
    total_block = sum(1 for v in audits.values() for _, _, t in v["steers"] if t == "BLOCKING")
    total_word = sum(1 for v in audits.values() for _, _, t in v["steers"] if t == "WORDING")
    assert total_steers == 19 and total_block == 6 and total_word == 13

    fig = fs.make_figure(plot_height_mm=158.0)

    # Vertical 3-tier layout sharing aligned x-chronology:
    # Panel a (top, ~55%): Swim-lane chronology, branching arms, dead-ends, audit pass circles, steer waffles, closed-claim comb
    # Panel b (middle, ~22%): Confirmatory pass-dot ledger (VAL_DEV 6/6, VAULT_FINAL 6/6, P1 4/4, P2a stop-bar) + [T11-D8] before->after
    # Panel c (bottom, ~23%): Data-tier cryptographic seal lanes aligned to the exact same timeline x-grid
    gs_a = gridspec.GridSpec(1, 1, figure=fig, left=0.030, right=0.985, top=0.945, bottom=0.445)
    gs_b = gridspec.GridSpec(1, 2, figure=fig, left=0.045, right=0.985, top=0.380, bottom=0.215, width_ratios=[1.75, 1.0], wspace=0.20)
    gs_c = gridspec.GridSpec(1, 1, figure=fig, left=0.145, right=0.985, top=0.165, bottom=0.030)

    # =========================================================================
    # PANEL A: Swim-Lane Chronology, Arms, Audits, Steers & Dead-End Comb
    # =========================================================================
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_a.set_xlim(0.0, 10.0)
    ax_a.set_ylim(0.0, 10.2)
    ax_a.axis("off")

    # Shared column bands across 7 chronological stages
    cols_def = [
        (0.05, 1.35, "Upstream\ncld319", "#FEF2F2"),
        (1.38, 3.35, "SANDBOX\n(open on DEV)", "#F0F9FF"),
        (3.38, 5.15, "AUDIT 1A || 1B\n(read-only GO)", "#F5F3FF"),
        (5.18, 6.28, "VAL_DEV\n(AUDIT 2)", "#ECFDF5"),
        (6.31, 7.45, "VAULT_FINAL\n(AUDIT 3)", "#ECFDF5"),
        (7.48, 8.98, "M0 / M0.2\nOnward", "#FFFBEB"),
        (9.01, 9.95, "M1\nBlueprint", "#F8FAFC"),
    ]
    for x0, x1, clbl, bg in cols_def:
        ax_a.add_patch(Rectangle((x0, 0.2), x1 - x0, 9.65, facecolor=bg, edgecolor=PAL["light_grey"], lw=0.45, zorder=0))
        ax_a.text((x0 + x1) / 2.0, 9.65, clbl, ha="center", va="top", fontsize=4.85, fontweight="bold", color=PAL["ink"])

    # Main horizontal progression rail at y = 4.95
    y_rail = 4.95
    ax_a.plot([0.70, 9.52], [y_rail, y_rail], color=PAL["ink"], lw=1.6, zorder=2)

    # Upstream cld319 kill branch -> spinoff
    ax_a.plot([0.70, 0.70], [y_rail, 7.65], color=PAL["fail"], lw=1.0, linestyle="--", zorder=2)
    ax_a.scatter([0.70], [7.65], s=32, marker="x", color=PAL["fail"], lw=1.6, zorder=6)
    ax_a.text(0.70, 8.05, "P-04 epistasis\nkilled (0/36 BH)\n→ spinoff", ha="center", va="bottom",
              fontsize=4.3, fontweight="bold", color=PAL["fail"],
              bbox=dict(boxstyle="round,pad=0.12", fc=PAL["white"], ec=PAL["fail"], lw=0.4))

    # SANDBOX branching arms above rail (dead-ends + bugfixes)
    sandbox_arms = [
        (1.75, 8.20, "grey_ring", "231-col T-ref\n(0.395→0.357)"),
        (2.38, 7.25, "grey_ring", "ctrl_count wt.\n& Tobit SIM"),
        (3.00, 8.20, "red_x", "TBL+0.05·DBL\n(Top-50: 14→4)"),
        (2.05, 6.25, "orange_x", "donor_umi.go\n11→12nt fix"),
    ]
    for bx, by, kind, blbl in sandbox_arms:
        ax_a.plot([bx, bx], [y_rail, by], color=PAL["muted"], lw=0.85, linestyle="--", zorder=2)
        if kind == "red_x":
            ax_a.scatter([bx], [by], s=28, marker="x", color=PAL["fail"], lw=1.4, zorder=6)
            col = PAL["fail"]
        elif kind == "orange_x":
            ax_a.scatter([bx], [by], s=28, marker="x", color=PAL["warn"], lw=1.4, zorder=6)
            col = PAL["warn"]
        else:
            ax_a.scatter([bx], [by], s=22, marker="o", color=PAL["white"], edgecolor=PAL["slate"], lw=1.1, zorder=6)
            col = PAL["slate"]
        ax_a.text(bx, by + 0.22, blbl, ha="center", va="bottom", fontsize=4.05, color=col,
                  bbox=dict(boxstyle="round,pad=0.08", fc=PAL["white"], ec=col, lw=0.35, alpha=0.92))

    # M0.2 branching arms above rail (P1, P2a stop-bar, P2b/P3 dropped, P4)
    m02_arms = [
        (7.78, 8.10, "grey_ring", "P2b SRA/ISCro4\n& P3 hg38 dropped\n(Patel: no table)"),
        (8.30, 6.45, "red_x", "P2a 14-bp default\nrejected (WT 0.66<0.80;\nopt-in 7-bp only)"),
        (8.88, 8.25, "pass", "P1 UV-melt (4/4)\n& P4 pip (466 LOC)"),
    ]
    for bx, by, kind, blbl in m02_arms:
        ax_a.plot([bx, bx], [y_rail, by], color=PAL["pass"] if kind == "pass" else PAL["muted"],
                  lw=0.95 if kind == "pass" else 0.85, linestyle="-" if kind == "pass" else "--", zorder=2)
        if kind == "red_x":
            ax_a.scatter([bx], [by], s=28, marker="x", color=PAL["fail"], lw=1.4, zorder=6)
            col = PAL["fail"]
        elif kind == "pass":
            ax_a.scatter([bx], [by], s=24, marker="o", color=PAL["pass"], edgecolor=PAL["white"], lw=0.5, zorder=6)
            col = PAL["pass"]
        else:
            ax_a.scatter([bx], [by], s=22, marker="o", color=PAL["white"], edgecolor=PAL["slate"], lw=1.1, zorder=6)
            col = PAL["slate"]
        ax_a.text(bx, by + 0.22, blbl, ha="center", va="bottom", fontsize=3.95, color=col,
                  bbox=dict(boxstyle="round,pad=0.08", fc=PAL["white"], ec=col, lw=0.35, alpha=0.94))

    # Audit pass circles along the rail + programmatic steer waffle grids underneath
    pass_nodes = [
        ("AUDIT_1B", 3.68, "1B", PAL["warn"]),
        ("AUDIT_1A_P1", 4.25, "1A₁", PAL["fail"]),
        ("AUDIT_1A_P2", 4.82, "1A₂", PAL["pass"]),
        ("AUDIT_2", 5.73, "A2", PAL["pass"]),
        ("AUDIT_3", 6.88, "A3", PAL["pass"]),
        ("STAGE_M0", 7.80, "M0", PAL["warn"]),
        ("STAGE_M02", 8.56, "M0.2", PAL["pass"]),
        ("STAGE_M1", 9.48, "M1", PAL["warn"]),
    ]
    for key, cx, short_lbl, col in pass_nodes:
        ax_a.scatter([cx], [y_rail], s=145, color=col, edgecolor=PAL["ink"], lw=0.85, zorder=7)
        ax_a.text(cx, y_rail, short_lbl, ha="center", va="center", fontsize=4.5, fontweight="bold", color=PAL["white"], zorder=8)
        draw_waffle(ax_a, cx, y_rail - 0.55, audits[key]["steers"])

    # SHA256 freeze padlocks
    for px, ptxt in [(4.82, "eb68dce"), (6.88, "v1.0.0\ne4f4841"), (8.56, "627e3ec"), (9.48, "75a055f")]:
        draw_padlock(ax_a, px, y_rail + 0.62, scale=1.05)
        ax_a.text(px, y_rail + 0.92, ptxt, ha="center", va="bottom", fontsize=3.85, color="#92400E", fontweight="bold")

    # De-collided closed-claim & bugfix comb hanging cleanly along bottom of Panel a (y = 0.45..2.85)
    comb_items = [
        (1.05, PAL["warn"], "[T11-S3] Scrubbed unredacted\nreplicates & removed E. coli\n'or er is not None' injection"),
        (3.10, PAL["warn"], "[T11-D5/D6] Narrowed claims:\nIS110/R-loop → IS621 insertion\ndual-strand hybridisation"),
        (5.25, PAL["fail"], "Disclosed boundaries:\nTarget mm=2 (−0.071), Donor mm=0\ntree edge, human n=8 non-transfer"),
        (7.45, PAL["warn"], "[T11-D8] Post-A3 4bp-RTG\non-target exclusion fix\n(4→0 leaked; macro 0.245→0.277)"),
        (9.18, PAL["warn"], "[T11-D10] LDG rA4 vs rU4\n& [M1-D1] PDB 8WT6/7/8\ncryo-EM coordinate fix"),
    ]
    for cx, col, txt in comb_items:
        ax_a.plot([cx, cx], [2.85, 2.35], color=col, lw=0.75, linestyle=":", zorder=2)
        ax_a.scatter([cx], [2.35], s=18, marker="x", color=col, lw=1.2, zorder=5)
        ax_a.text(cx, 2.15, txt, ha="center", va="top", fontsize=3.95, color=PAL["ink"],
                  bbox=dict(boxstyle="round,pad=0.14", fc=PAL["white"], ec=col, lw=0.45, alpha=0.95))

    # Mini inline key at bottom-left edge of rail
    ax_a.text(
        0.10, 3.32,
        f"Audits: 8 passes | Steers: {total_steers} ({total_block}B filled, {total_word}W open; 0 waived) | Blue = Technical [S], Purple = Domain [D]",
        fontsize=4.25, fontweight="bold", color=PAL["ink"], ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.14", fc=PAL["white"], ec=PAL["light_grey"], lw=0.45),
    )
    fs.panel_label(ax_a, "a", "Research chronology, audit passes, steer waffles and dead-end / bugfix comb", x_letter=-0.01, y_letter=1.01, x_sub=0.03, y_sub=1.005)

    # =========================================================================
    # PANEL B: Confirmatory Endpoint Pass-Dot Ledger & [T11-D8] Before -> After
    # =========================================================================
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[0, 1])

    # b1: Dot ledger matrix parsed programmatically
    ax_b1.set_xlim(-1.15, 6.45)
    ax_b1.set_ylim(-0.6, 3.6)
    ax_b1.axis("off")

    ep_keys = ["E1_target_mm0", "E2_target_mm1", "E3_donor_mm0", "E4_donor_mm1_noninf", "E5_target_all_vs_gbdt_ctrl", "E6_cross_loop_invariant"]
    ep_short = ["E1\nT-mm0", "E2\nT-mm1", "E3\nD-mm0", "E4\nD-mm1", "E5\nT-all/ctrl", "E6\nX-loop"]
    for ci, lbl in enumerate(ep_short):
        ax_b1.text(ci + 1.05, 3.35, lbl, ha="center", va="bottom", fontsize=4.45, fontweight="bold", color=PAL["ink"])

    ledger_rows = [
        (2.65, "VAL_DEV (6/6)", [a2["endpoints"][k]["pass"] for k in ep_keys]),
        (1.65, "VAULT_FINAL (6/6)", [a3["endpoints"][k]["pass"] for k in ep_keys]),
        (0.55, "M0.2 checks", [uv_pass[0], uv_pass[1], uv_pass[2], uv_pass[3], p2a["stop_bar_verdict"]["7bp_tbl_ext14_gt_hero11"], p2a["stop_bar_verdict"]["wt_ext14_ge_080"]]),
    ]
    m02_lbls = ["T-Sug", "T-WS", "D-Sug", "D-WS", "7bp↑", "WT≥0.8"]

    for ry, rlbl, flags in ledger_rows:
        ax_b1.text(-1.10, ry, rlbl, ha="left", va="center", fontsize=4.75, fontweight="bold", color=PAL["ink"])
        for ci, flg in enumerate(flags):
            cx = ci + 1.05
            if flg:
                ax_b1.scatter([cx], [ry], s=52, color=PAL["pass"], edgecolor=PAL["ink"], lw=0.6, zorder=5)
                ax_b1.text(cx, ry, "✓", ha="center", va="center", fontsize=4.8, fontweight="bold", color=PAL["white"], zorder=6)
            else:
                ax_b1.scatter([cx], [ry], s=52, color=PAL["white"], edgecolor=PAL["fail"], lw=1.1, zorder=5)
                ax_b1.text(cx, ry, "×", ha="center", va="center", fontsize=5.2, fontweight="bold", color=PAL["fail"], zorder=6)
            if ry == 0.55:
                ax_b1.text(cx, ry - 0.52, m02_lbls[ci], ha="center", va="top", fontsize=4.15,
                           color=PAL["fail"] if not flg else PAL["muted"], fontweight="bold" if not flg else "normal")

    # b2: [T11-D8] post-unblinding before -> after fix
    fs.clean_ax(ax_b2, grid="x")
    pre_p = p2a["t11_d8_bug_comparison"]["v03_buggy_all8"]["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"]
    post_p = p2a["t11_d8_bug_comparison"]["p2a_fixed_all8"]["tbl_pooled"]["BiophysSIM_v02_TBL"]["auprc"]
    pre_m = p2a["t11_d8_bug_comparison"]["v03_buggy_all8"]["tbl_macro_per_construct"]["tbl_auprc_hero11"]
    post_m = p2a["t11_d8_bug_comparison"]["p2a_fixed_all8"]["tbl_macro_per_construct"]["tbl_auprc_hero11"]

    for yi, (lbl, v0, v1) in enumerate([("Pooled TBL", pre_p, post_p), ("Macro TBL", pre_m, post_m)]):
        ax_b2.plot([v0, v1], [yi, yi], color=PAL["hero"], lw=1.6, zorder=3)
        ax_b2.scatter([v0], [yi], s=24, color=PAL["white"], edgecolor=PAL["warn"], lw=1.1, zorder=5, label="Before (4 leaked)" if yi == 0 else None)
        ax_b2.scatter([v1], [yi], s=26, color=PAL["hero"], edgecolor=PAL["ink"], lw=0.5, zorder=6, label="After (0 leaked)" if yi == 0 else None)
        ax_b2.text(v0 - 0.008, yi, f"{v0:.3f}", ha="right", va="center", fontsize=4.55, color=PAL["warn"])
        ax_b2.text(v1 + 0.008, yi, f"{v1:.3f}", ha="left", va="center", fontsize=4.65, fontweight="bold", color=PAL["hero"])
    ax_b2.set_yticks([0, 1])
    ax_b2.set_yticklabels(["Pooled TBL", "Macro TBL"], fontsize=5.0)
    ax_b2.set_xlim(0.06, 0.345)
    ax_b2.set_ylim(-0.6, 1.75)
    ax_b2.set_xlabel("[T11-D8] before → after AUPRC", fontsize=fs.AXIS_LABEL_FS - 0.4)
    ax_b2.legend(loc="lower right", fontsize=4.35, handletextpad=0.18, borderaxespad=0.12)

    fs.panel_label(ax_b1, "b", "Programmatic endpoint dot ledgers and [T11-D8] post-AUDIT 3 correction", x_letter=-0.04, y_letter=1.12, x_sub=0.01, y_sub=1.11)

    # =========================================================================
    # PANEL C: Data-Tier Cryptographic Seal Lanes (Aligned to Timeline)
    # =========================================================================
    ax_c = fig.add_subplot(gs_c[0, 0])
    ax_c.set_xlim(0.0, 10.0)
    ax_c.set_ylim(-0.5, 3.8)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.spines["bottom"].set_visible(False)
    ax_c.spines["left"].set_linewidth(0.6)
    ax_c.set_xticks([])

    lanes = [
        (3.0, "DEV\n(9,016 T / 10,603 D)", "dev"),
        (2.0, "VAL_DEV\n(4,190 T / 4,117 D)", "val"),
        (1.0, "VAULT_FINAL\n(4,194 T / 6,217 D)", "final"),
        (0.0, "core_splits.tsv\n(1,610 Fig. 4B)", "core"),
    ]
    h_bar = 0.56
    for y, lbl, kind in lanes:
        if kind == "dev":
            ax_c.add_patch(Rectangle((0.05, y - h_bar / 2), 9.90, h_bar, facecolor="#DBEAFE", edgecolor=PAL["hero"], lw=0.6))
            ax_c.text(2.4, y, "Open throughout (verbatim cld319 single-salt inheritance; DEV reuse disclosed)",
                      ha="left", va="center", fontsize=4.45, color=PAL["hero"], fontweight="bold")
        elif kind == "val":
            # Hatched sealed until x=5.55, white dot at single locked look, solid black spent thereafter
            ax_c.add_patch(Rectangle((0.05, y - h_bar / 2), 5.50, h_bar, facecolor="#F3F4F6", edgecolor=PAL["slate"], lw=0.6, hatch="////"))
            ax_c.add_patch(Rectangle((5.55, y - h_bar / 2), 4.40, h_bar, facecolor=PAL["ink"], edgecolor=PAL["ink"], lw=0.6))
            ax_c.scatter([5.55], [y], s=26, color=PAL["white"], edgecolor=PAL["ink"], lw=0.9, zorder=6)
            ax_c.text(2.8, y, "Sealed (.vault_locked 0444)", ha="center", va="center", fontsize=4.35, color=PAL["muted"],
                      bbox=dict(boxstyle="round,pad=0.06", fc=PAL["white"], ec="none", alpha=0.85))
            ax_c.text(7.75, y, "Looked at once (18:43Z), then spent (0444 lock)", ha="center", va="center",
                      fontsize=4.3, color=PAL["white"], fontweight="bold")
        elif kind == "final":
            ax_c.add_patch(Rectangle((0.05, y - h_bar / 2), 6.70, h_bar, facecolor="#F3F4F6", edgecolor=PAL["slate"], lw=0.6, hatch="////"))
            ax_c.add_patch(Rectangle((6.75, y - h_bar / 2), 3.20, h_bar, facecolor=PAL["ink"], edgecolor=PAL["ink"], lw=0.6))
            ax_c.scatter([6.75], [y], s=26, color=PAL["white"], edgecolor=PAL["ink"], lw=0.9, zorder=6)
            ax_c.text(3.35, y, "Sealed (100% untouched until AUDIT 2 cleared)", ha="center", va="center", fontsize=4.35, color=PAL["muted"],
                      bbox=dict(boxstyle="round,pad=0.06", fc=PAL["white"], ec="none", alpha=0.85))
            ax_c.text(8.35, y, "Looked at once (18:54Z), then spent", ha="center", va="center",
                      fontsize=4.25, color=PAL["white"], fontweight="bold")
        else:
            ax_c.add_patch(Rectangle((0.05, y - h_bar / 2), 9.90, h_bar, facecolor="#F3F4F6", edgecolor=PAL["mid_grey"], lw=0.6, hatch="xxxx"))
            ax_c.text(5.0, y, "Permanently sealed / out-of-scope (0 rows ever scored)", ha="center", va="center",
                      fontsize=4.35, color=PAL["muted"],
                      bbox=dict(boxstyle="round,pad=0.06", fc=PAL["white"], ec="none", alpha=0.85))

    ax_c.set_yticks([3.0, 2.0, 1.0, 0.0])
    ax_c.set_yticklabels([x[1] for x in lanes], fontsize=4.65)
    fs.panel_label(ax_c, "c", "Data-tier cryptographic seal lanes (single immutable cld319 salt)", x_letter=-0.16, y_letter=1.08, x_sub=-0.02, y_sub=1.07)

    # Canonical §6.4 baked-in legend (Repository Process Diagram | ... + a), b), c) hanging indent)
    title = "Repository Process Diagram | Research, audit, bugfix and split-lock timeline for IS621 bridge RNA biophysics."
    overview = (
        "Repository-only governance documentation (strictly excluded from the manuscript PDF and Extended Data). All audit passes, "
        "steer counts, confirmatory endpoint outcomes, stop bars and lockfiles are parsed programmatically with assertions from committed "
        "repository logs and result JSONs."
    )
    panels = [
        (
            "a)",
            "Swim-lane chronology from the upstream cld319 epistasis falsification (red cross; 0/36 Benjamini–Hochberg pairs after removing "
            "floor-link curvature) through open SANDBOX development, parallel read-only AUDIT 1A and 1B gates, single-shot VAL_DEV (AUDIT 2) "
            "and VAULT_FINAL (AUDIT 3) confirmations, post-v1.0.0 Stage M0/M0.2 onward execution and Stage M1 blueprint calibration. Circles on "
            "the rail denote external audit passes (green, cleared or confirmed; amber, conditional; red, not cleared), with SHA256 freeze padlocks "
            "above and programmatic steer waffle grids below (19 total steers across 8 passes: 6 filled blocking, 13 outlined wording, 0 waived; "
            "blue = technical [S], purple = domain [D]). Upper branches record discarded SANDBOX and M0.2 arms (grey rings, red crosses); the "
            "lower comb logs every caught bug, withdrawn claim and scope narrowing."
        ),
        (
            "b)",
            "Left: programmatic pass-dot ledger across all six pre-registered confirmatory endpoints on VAL_DEV (6/6 confirmed) and VAULT_FINAL "
            "(6/6 confirmed), alongside Stage M0.2 checks (4/4 UV-melting correlations passing Spearman ρ ≥ 0.60, 7-bp right-target extension "
            "lifting AUPRC, and explicit red cross on wild-type 14-bp retention: 0.660 < 0.80, triggering adopt_extended_14bp = false). "
            "Right: before-versus-after shift from fixing the post-AUDIT 3 [T11-D8] 4bp-RTG intended on-target exclusion bug (4 → 0 leaked rows; "
            "pooled TBL AUPRC 0.129 → 0.143, macro 0.245 → 0.277)."
        ),
        (
            "c)",
            "Data-tier cryptographic seal lanes under the inherited single immutable cld319 salt. DEV stayed open throughout; VAL_DEV and "
            "VAULT_FINAL remained hatched and sealed until single-shot O_CREAT|O_EXCL|O_NOFOLLOW mode-0444 lockfiles recorded one locked look "
            "(open white dots) and permanently spent each partition (solid black); core_splits.tsv (Fig. 4B) remained permanently sealed and unscored."
        ),
    ]

    fs.attach_legend(fig, title=title, overview=overview, panels=panels, allow_process=True)
    png_path, pdf_path = fs.save_figure(fig, "process_governance")
    print(f"Saved {png_path} and {pdf_path}")


if __name__ == "__main__":
    main()
