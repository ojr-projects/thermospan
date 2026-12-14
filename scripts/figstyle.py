"""Shared publication figure styling and Knuth-Plass legend engine for IS621 bridge RNA biophysics.

Implements docs/GOVERNANCE.md §§5 & 6.2-6.4:
- Nature-grade 180 mm composite width, 320 DPI PNG + vector PDF (TrueType fonttype 42)
- Consistent CVD-safe semantic colour palette bound across all figures
- Canonical baked-in legend below canvas:
    * subtle #BDBDBD (0.45 pt) hairline ~2 mm above bold title
    * bold "Fig. N | Concise headline sentence." (Sentence case, British English)
    * optional 1-2 plain-English overview sentences
    * hanging-indent bold "a)", "b)", "c)" panel descriptions at axis-label size (6.8 pt, line_h=1.25)
    * Knuth-Plass dynamic-programming balanced line wrapper with atomic math/unit tokens
      and anti-runt final-line penalties (< 25% width or <= 2 short words)
- Built-in prose/terminology linter to enforce British English and zero leaked internal tokens.
"""

from __future__ import annotations

import io
import math
import pathlib
import re
from typing import Iterable

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfFile, RendererPdf
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

# Physical geometry constants
MM_TO_IN = 1.0 / 25.4
PT_TO_IN = 1.0 / 72.0
MM_TO_PT = 72.0 / 25.4

FIG_W_MM = 180.0
FIG_W_IN = FIG_W_MM * MM_TO_IN
MARGIN_LR_MM = 5.0
DPI = 320

# Typography
FONT_FAMILY = "DejaVu Sans"
LEGEND_FS = 6.8        # axis-label font size (6.5-7.0 pt per GOVERNANCE §6.4)
LEGEND_LINE_H = 1.25
AXIS_LABEL_FS = 6.8
TICK_FS = 5.9
ANNOT_FS = 5.8
PANEL_LETTER_FS = 9.0
PANEL_SUBTITLE_FS = 6.8

# Semantic CVD-safe muted autumnal colour palette (bound consistently across all figures)
PAL = {
    # Neutral inks & hairlines
    "ink": "#1F1E1C",
    "muted": "#5E5A54",
    "slate": "#6C7680",
    "light_grey": "#E2DDD6",
    "mid_grey": "#A39D95",
    "hairline": "#BDBDBD",
    "panel_bg": "#F7F4EE",
    "white": "#FFFFFF",

    # Hero & model colours (washed-out autumnal CVD-safe)
    "hero": "#48748C",        # Washed-out slate-teal blue: ThermoSpan (11-bp)
    "hero_light": "#9DB7C4",  # Misty slate-blue tint
    "hero_ext14": "#5E8C71",  # Dusty sage green: Opt-in 14-bp biophysical extension
    "hero_tscale": "#3E6650", # Deep muted moss green: 14-bp target-slope scaling
    "m0": "#7A746C",          # Warm taupe-stone: Mononucleotide baseline
    "gbdt": "#B86B43",        # Muted burnt sienna / terracotta: 455-feature GBDT
    "be": "#7B4453",          # Muted burgundy-plum: BridgeEvaluator (RNAforester / 11-mer Lev)
    "crispr": "#B68590",      # Dusty rose-mauve: CRISPRoff-adapted physical dG
    "full14": "#C49545",      # Warm muted ochre / harvest amber: 14-mer Levenshtein baseline
    "designer": "#A6A098",    # Warm light stone: BridgeRNADesigner rules

    # Loop / screen colours
    "target": "#48748C",      # Washed-out slate-teal blue: Target (TBL)
    "donor": "#7C607E",       # Muted mauve-plum: Donor (DBL)
    "donor_light": "#C2B1C3", # Soft washed mauve tint

    # Mismatch strata colours
    "mm0": "#48748C",         # Matched guides
    "mm1": "#B86B43",         # Single mismatches
    "mm2": "#7C607E",         # Double mismatches
    "ctrl": "#A6A098",        # Negative controls

    # Status / governance semantic accents & soft single-cue tints
    "pass": "#5E8C71",
    "fail": "#A95046",
    "warn": "#C49545",
    "neutral_band": "#EFECE6",
    "tint_slate": "#EDF2F4",
    "tint_sage": "#EDF2EE",
    "tint_ochre": "#F6EFE0",
    "tint_terra": "#F6ECE6",
    "tint_fail": "#F5EAE7",
    "tint_plum": "#F2EDF2",
}

# Muted autumnal colormaps (sequential & zero-centered diverging)
CMAP_PLUM_SEQ = LinearSegmentedColormap.from_list(
    "autumn_plum_seq",
    ["#F7F4EE", "#D7C9D6", "#9D809E", "#5A3F5C"],
)
CMAP_AUTUMN_SEQ = LinearSegmentedColormap.from_list(
    "autumn_seq",
    [(0.0, "#F7F3EA"), (0.34, "#E2C999"), (0.55, "#C1986B"), (0.66, "#8D513A"), (1.0, "#4B291E")],
)
CMAP_SLATE_TERRA_DIV = LinearSegmentedColormap.from_list(
    "slate_terra_div",
    [
        (0.00, "#385368"),
        (0.22, "#5E7B91"),
        (0.36, "#B2C1CD"),
        (0.50, "#F7F4EE"),
        (0.64, "#DBB4A1"),
        (0.78, "#AA644F"),
        (1.00, "#7D3729"),
    ],
)

WS_ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = WS_ROOT
MULTICOLLIS_ROOT = WS_ROOT.parent / "Multicollis-maximalis"
RESULTS_DIR = WS_ROOT / "results"
FIGURES_DIR = WS_ROOT / "figures"
SCRATCH_DIR = (
    WS_ROOT / "scratch"
    if (WS_ROOT / "scratch" / "processed").exists()
    else MULTICOLLIS_ROOT / "scratch" / "11_bridge_rna_biophysics"
)
CLD319_RESULTS_DIR = MULTICOLLIS_ROOT / "workspaces" / "cld319_bridge_rna_epistasis" / "results"


def apply_rcparams() -> None:
    """Apply uniform Nature-grade matplotlib rcParams."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [FONT_FAMILY, "Arial", "Helvetica"],
        "mathtext.fontset": "dejavusans",
        "font.size": AXIS_LABEL_FS,
        "axes.titlesize": PANEL_SUBTITLE_FS,
        "axes.labelsize": AXIS_LABEL_FS,
        "axes.labelcolor": PAL["ink"],
        "axes.edgecolor": PAL["ink"],
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": TICK_FS,
        "ytick.labelsize": TICK_FS,
        "xtick.color": PAL["ink"],
        "ytick.color": PAL["ink"],
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.major.pad": 2.2,
        "ytick.major.pad": 2.2,
        "axes.labelpad": 2.6,
        "legend.fontsize": TICK_FS,
        "legend.frameon": False,
        "grid.color": PAL["light_grey"],
        "grid.linewidth": 0.45,
        "grid.linestyle": "-",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": DPI,
        "figure.facecolor": PAL["white"],
        "axes.facecolor": PAL["white"],
    })


def make_figure(plot_height_mm: float, width_mm: float = FIG_W_MM) -> plt.Figure:
    """Create a base figure sized strictly for the plot region; attach_legend extends downward."""
    apply_rcparams()
    fig = plt.figure(figsize=(width_mm * MM_TO_IN, plot_height_mm * MM_TO_IN), dpi=DPI)
    fig._plot_height_mm = float(plot_height_mm)  # type: ignore[attr-defined]
    fig._width_mm = float(width_mm)  # type: ignore[attr-defined]
    return fig


def clean_ax(ax: plt.Axes, grid: str | None = None) -> plt.Axes:
    """Apply crisp spine removal, tick sizing, and optional subtle grid."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.spines["left"].set_color(PAL["ink"])
    ax.spines["bottom"].set_color(PAL["ink"])
    ax.tick_params(direction="out", width=0.55, length=2.6, colors=PAL["ink"], labelsize=TICK_FS)
    if grid in ("x", "y", "both"):
        ax.set_axisbelow(True)
        ax.grid(axis=grid, color=PAL["light_grey"], linewidth=0.45, linestyle="-", alpha=0.85)
    else:
        ax.grid(False)
    return ax


def panel_label(
    ax: plt.Axes,
    letter: str,
    subtitle: str | None = None,
    x_letter: float = -0.11,
    y_letter: float = 1.07,
    x_sub: float = 0.0,
    y_sub: float = 1.06,
) -> None:
    """Draw uniform bold lowercase panel letter and optional concise italic subtitle."""
    ax.text(
        x_letter,
        y_letter,
        letter,
        transform=ax.transAxes,
        fontsize=PANEL_LETTER_FS,
        fontweight="bold",
        color=PAL["ink"],
        va="bottom",
        ha="left",
    )
    if subtitle:
        ax.text(
            x_sub,
            y_sub,
            subtitle,
            transform=ax.transAxes,
            fontsize=PANEL_SUBTITLE_FS,
            fontstyle="italic",
            color=PAL["ink"],
            va="bottom",
            ha="left",
        )


def eval_spline(eta: np.ndarray | float, knots: list[float], g_raw: list[float]) -> np.ndarray:
    """Evaluate the frozen cubic spline link identically to thermospan.scorer._eval_spline."""
    arr = np.atleast_1d(np.asarray(eta, dtype=np.float64))
    m = 4 + len(knots)
    lo, hi = knots[0] - 0.15, knots[-1] + 0.15

    def bd(val: float):
        b = [1.0, val, val * val, val ** 3] + [0.0] * len(knots)
        d = [0.0, 1.0, 2.0 * val, 3.0 * val * val] + [0.0] * len(knots)
        for k, kn in enumerate(knots):
            if val > kn:
                df = val - kn
                b[4 + k] = df ** 3
                d[4 + k] = 3.0 * df * df
        return b, d

    out = np.empty_like(arr)
    for idx, e in enumerate(arr):
        if e < lo:
            b, d = bd(lo)
            b = [b[j] + d[j] * (e - lo) for j in range(m)]
        elif e > hi:
            b, d = bd(hi)
            b = [b[j] + d[j] * (e - hi) for j in range(m)]
        else:
            b, _ = bd(float(e))
        out[idx] = sum(b[j] * g_raw[j] for j in range(m))
    return out


# ---------------------------------------------------------------------------
# Styled inline tokeniser + exact Agg text measurement + Knuth-Plass DP wrap
# ---------------------------------------------------------------------------

# StyledRun = (text, weight, style)
StyledRun = tuple[str, str, str]
# AtomicToken = list[StyledRun]
AtomicToken = list[StyledRun]

_ATOMIC_PATTERNS = [
    # Scientific notation like 1.0 × 10⁻⁴ or 2.1 × 10⁻⁵
    r"[−\-+]?\d+(?:\.\d+)?\s*×\s*10[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+",
    # Relational expressions like p ≤ 0.001, p < 0.04, r = 0.960, ρ = 0.874, R² = 0.734, n = 8, h ≤ 4
    r"(?:\*?[pPrRnNhρΔ]\*?(?:²|₂|12)?|AUPRC|AUROC|SMD|KS|CI|MFE|ΔΔG°₃₇|ΔG)\s*[=≤≥<>±→↔]\s*[−\-+]?\d+(?:\.\d+)?(?:[%×]|–[−\-+]?\d+(?:\.\d+)?%?)?",
    # Number + unit pairs like 5–6.5 kcal/mol, 142 kb, 177 nt, 4.56 Mb, 95% CI, 10 kcal/mol
    r"[−\-+]?\d+(?:\.\d+)?(?:–\d+(?:\.\d+)?)?\s+(?:kcal/mol|bp|nt|kb|Mb|mm|pt|CI|families|loci|constructs|pairs|sites|oligos|hits|reads|guides)",
    # PDB codes & figure references like PDB: 8WT6/8WT7/8WT8, Fig. 1, Table 1
    r"PDB:\s*8WT6(?:/8WT7(?:/8WT8)?)?",
    r"(?:Extended\s+Data\s+)?Fig\.\s*\d+[a-z]?",
    r"Supplementary\s+(?:Note|Table)\s+S?\d+",
    # Parenthesised short numeric ratios or intervals like (47/50), (n = 8), (p < 0.04)
    r"\([a-zA-ZρΔ²*\s]{0,6}[=≤≥<>]?\s*[−\-+]?\d+(?:\.\d+)?(?:/\d+|%|×)?\)",
    # Arrows between two short numbers like 0.85 → 0.66 or 4 → 0
    r"[−\-+]?\d+(?:\.\d+)?%?\s*[→↔]\s*[−\-+]?\d+(?:\.\d+)?%?",
    # Species binomials like *E. coli*, *B. thetaiotaomicron*
    r"\*E\.\s+coli\*",
    r"\*Escherichia\s+coli\*",
    # Ranges with spaces like 'to 0.66' kept normal, but '× 10⁻⁴' handled above
]
_ATOMIC_RE = re.compile("|".join(f"(?:{p})" for p in _ATOMIC_PATTERNS))


def _parse_styled_runs(chunk: str, default_weight: str = "normal") -> AtomicToken:
    """Parse lightweight **bold** and *italic* markup into StyledRun tuples."""
    runs: AtomicToken = []
    pos = 0
    pattern = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*)")
    for m in pattern.finditer(chunk):
        if m.start() > pos:
            runs.append((chunk[pos:m.start()], default_weight, "normal"))
        tok = m.group(0)
        if tok.startswith("**"):
            runs.append((tok[2:-2], "bold", "normal"))
        else:
            runs.append((tok[1:-1], default_weight, "italic"))
        pos = m.end()
    if pos < len(chunk):
        runs.append((chunk[pos:], default_weight, "normal"))
    return [r for r in runs if r[0]]


def tokenize_atomic(text: str, default_weight: str = "normal") -> list[AtomicToken]:
    """Split text into atomic non-breaking tokens preserving inline bold/italic styles."""
    # Replace spaces inside protected spans with a Private-Use sentinel (not Unicode whitespace!)
    SENTINEL = "\uE000"
    protected = _ATOMIC_RE.sub(lambda m: m.group(0).replace(" ", SENTINEL), text.strip())
    # Also keep short multi-word *italic* phrases (e.g. *E. coli*, *in vivo*) unbroken if <= 2 words
    protected = re.sub(
        r"\*([A-Za-z0-9.\-]+\s+[A-Za-z0-9.\-]+)\*",
        lambda m: "*" + m.group(1).replace(" ", SENTINEL) + "*",
        protected,
    )
    raw_words = protected.split()
    tokens: list[AtomicToken] = []
    for w in raw_words:
        w_clean = w.replace(SENTINEL, " ")
        runs = _parse_styled_runs(w_clean, default_weight=default_weight)
        if runs:
            tokens.append(runs)
    return tokens


def _token_plain_text(tok: AtomicToken) -> str:
    return "".join(r[0] for r in tok)


class _TextMeasurer:
    """Exact font metric measurer using unhinted PDF + Agg advance widths."""

    def __init__(self, fontsize: float = LEGEND_FS):
        self.fontsize = fontsize
        self._fig = plt.figure(figsize=(4, 1), dpi=DPI)
        self._canvas = FigureCanvasAgg(self._fig)
        self._canvas.draw()
        self._renderer = self._canvas.get_renderer()
        self._pdf_buf = io.BytesIO()
        self._pdf_file = PdfFile(self._pdf_buf)
        self._pdf_renderer = RendererPdf(self._pdf_file, 72, 1, 4)
        self._cache: dict[tuple[str, str, str], float] = {}

    def measure_run_pt(self, text: str, weight: str = "normal", style: str = "normal") -> float:
        key = (text, weight, style)
        if key in self._cache:
            return self._cache[key]
        t = self._fig.text(
            0.0, 0.0, text,
            fontsize=self.fontsize,
            fontweight=weight,
            fontstyle=style,
            fontfamily=FONT_FAMILY,
        )
        fp = t.get_fontproperties()
        w_pdf, _, _ = self._pdf_renderer.get_text_width_height_descent(text, fp, ismath=False)
        w_agg, _, _ = self._renderer.get_text_width_height_descent(text, fp, ismath=False)
        t.remove()
        w_pt = max(float(w_pdf), float(w_agg) * 72.0 / DPI)
        self._cache[key] = w_pt
        return w_pt

    def measure_token_pt(self, tok: AtomicToken) -> float:
        return sum(self.measure_run_pt(txt, wt, st) for txt, wt, st in tok)

    def space_pt(self, weight: str = "normal") -> float:
        # Measure advance width difference between "a b" and "ab" for exact inter-word space
        return max(1.4, self.measure_run_pt("a b", weight, "normal") - self.measure_run_pt("ab", weight, "normal"))

    def close(self) -> None:
        try:
            self._pdf_file.finalize()
        except Exception:
            pass
        plt.close(self._fig)


def wrap_knuth_plass(
    tokens: list[AtomicToken],
    measurer: _TextMeasurer,
    first_line_width_pt: float,
    cont_line_width_pt: float,
) -> list[list[AtomicToken]]:
    """Optimal balanced DP line wrapper with heavy anti-runt penalty on the final line."""
    n = len(tokens)
    if n == 0:
        return []
    widths = [measurer.measure_token_pt(tok) for tok in tokens]
    sp = measurer.space_pt()

    # Prefix sums for O(1) line width lookup
    pref = [0.0] * (n + 1)
    for i in range(n):
        pref[i + 1] = pref[i] + widths[i]

    def line_width(i: int, j: int) -> float:
        return (pref[j] - pref[i]) + sp * max(0, j - i - 1)

    INF = 1e18
    # dp_cost[i] = min cost to lay out tokens[i:n] assuming line starting at i has width cont_line_width_pt
    # We compute separately for i == 0 (first_line_width_pt) and i > 0 (cont_line_width_pt).
    dp = [INF] * (n + 1)
    nxt = [n] * (n + 1)
    dp[n] = 0.0

    for i in range(n - 1, -1, -1):
        max_w = first_line_width_pt if i == 0 else cont_line_width_pt
        for j in range(i + 1, n + 1):
            w = line_width(i, j)
            if w > max_w + 1e-6:
                if j == i + 1:
                    # Single oversized token must still be placed
                    pass
                else:
                    break
            ratio = max(0.0, (max_w - w) / max_w)
            if j == n:
                # Final line: prefer reasonably full final line, heavily penalise runts
                # Only penalise runt if there is more than one line (i > 0)
                cost = 18.0 * (ratio ** 2)
                if i > 0:
                    n_words = j - i
                    plain_chars = sum(len(_token_plain_text(tokens[k])) for k in range(i, j)) + max(0, n_words - 1)
                    if (w / max_w) < 0.25:
                        cost += 8000.0 * (0.25 - w / max_w + 0.1)
                    if n_words <= 2 and plain_chars < 14:
                        cost += 6000.0
            else:
                # Non-final line: cubic slack penalty balances line lengths evenly
                cost = 120.0 * (ratio ** 3) + 1.5
            total = cost + dp[j]
            if total < dp[i]:
                dp[i] = total
                nxt[i] = j

    lines: list[list[AtomicToken]] = []
    idx = 0
    while idx < n:
        j = nxt[idx]
        if j <= idx:
            j = idx + 1
        lines.append(tokens[idx:j])
        idx = j
    return lines


# ---------------------------------------------------------------------------
# Prose / terminology lint check
# ---------------------------------------------------------------------------

_US_SPELLING_RE = re.compile(
    r"\b(?:modeling|modeled|color|colored|colors|analyzed|analyzing|standardize|standardized|"
    r"regularized|regularizing|artifact|artifacts|neighboring|generalizes|generalized|"
    r"characterize|characterized|favor|favors|favored|hybridization|localization|stabilization)\b",
    re.IGNORECASE,
)
_ENOTATION_RE = re.compile(r"\b\d+(?:\.\d+)?e[+\-]?\d+\b")
_FORBIDDEN_MAIN_PATTERNS = [
    (r"\bDEV\b", "DEV"),
    (r"\bVAL_DEV\b", "VAL_DEV"),
    (r"\bVAULT_FINAL\b", "VAULT_FINAL"),
    (r"\bvault\b", "vault"),
    (r"pre-?registered", "pre-registered"),
    (r"locked\s+test", "locked test"),
    (r"How\s+to\s+read", "How to read"),
    (r"\bmm=[012]\b", "mm=0/1/2"),
    (r"\b[47]bp-RTG\b", "4bp-RTG/7bp-RTG"),
    (r"\bfold_punp_core\b", "fold_punp_core"),
    (r"\br2_train\b", "r2_train"),
    (r"\bHero_v02\b", "Hero_v02"),
    (r"\bM0_B54_Base\b", "M0_B54_Base"),
    (r"\bbattery_[ABC]\b", "battery_A/B/C"),
    (r"\bSMD\b", "SMD"),
]


def lint_figure_strings(texts: Iterable[str], allow_process: bool = False) -> None:
    """Assert GOVERNANCE.md §§6.2-6.4 terminology, British English, and notation hygiene."""
    errors: list[str] = []
    for raw in texts:
        if not raw:
            continue
        # Strip inline markdown stars for inspection
        s = raw.replace("**", "").replace("*", "")
        m_us = _US_SPELLING_RE.search(s)
        if m_us:
            errors.append(f"US spelling '{m_us.group(0)}' in: {s[:90]}")
        m_e = _ENOTATION_RE.search(s)
        if m_e:
            errors.append(f"Computer e-notation '{m_e.group(0)}' in: {s[:90]}")
        if not allow_process:
            for pat, label in _FORBIDDEN_MAIN_PATTERNS:
                if re.search(pat, s, re.IGNORECASE if label in ("vault", "pre-registered", "locked test", "How to read") else 0):
                    errors.append(f"Forbidden token '{label}' in: {s[:90]}")
            if "_" in s:
                errors.append(f"Raw underscore '_' in: {s[:90]}")
    if errors:
        raise ValueError("Figure text lint failed:\n  - " + "\n  - ".join(errors))


def attach_legend(
    fig: plt.Figure,
    title: str,
    panels: list[tuple[str, str]],
    overview: str | None = None,
    gap_above_hairline_mm: float = 2.8,
    gap_hairline_to_title_mm: float = 2.0,
    bottom_pad_mm: float = 3.5,
    allow_process: bool = False,
) -> float:
    """Extend figure canvas downward and render canonical §6.4 hairline + DP-wrapped hanging-indent legend.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure created by make_figure(plot_height_mm).
    title : str
        Line 1 bold headline, e.g. "Fig. 1 | Concise headline sentence."
    panels : list[tuple[str, str]]
        List of (panel_label, plain_english_text), e.g. [("a)", "Description..."), ("b)", "...")].
    overview : str | None
        Optional 1-2 sentence plain-English overview rendered between title and a)/b)/c).
    allow_process : bool
        Set True ONLY for repository-only process_governance diagram.
    """
    # Lint all legend text before rendering
    all_strs = [title] + ([overview] if overview else []) + [f"{lbl} {txt}" for lbl, txt in panels]
    lint_figure_strings(all_strs, allow_process=allow_process)

    width_mm = float(getattr(fig, "_width_mm", FIG_W_MM))
    plot_h_mm = float(getattr(fig, "_plot_height_mm", fig.get_figheight() / MM_TO_IN))
    legend_w_pt = (width_mm - 2.0 * MARGIN_LR_MM) * MM_TO_PT
    lh_pt = LEGEND_FS * LEGEND_LINE_H

    measurer = _TextMeasurer(fontsize=LEGEND_FS)
    try:
        sp_pt = measurer.space_pt()

        # Layout plan: list of (y_offset_pt_from_title_top, x_indent_pt, list[AtomicToken], optional_bold_prefix)
        # We build each block and track cursor y_pt downward from top of title.
        draw_items: list[tuple[float, float, list[AtomicToken], str | None]] = []
        y_pt = 0.0

        # 1. Bold title (may wrap cleanly if longer than 1 line)
        title_tokens = tokenize_atomic(title, default_weight="bold")
        title_lines = wrap_knuth_plass(title_tokens, measurer, legend_w_pt, legend_w_pt)
        for line_toks in title_lines:
            draw_items.append((y_pt, 0.0, line_toks, None))
            y_pt += lh_pt

        # 2. Optional overview paragraph
        if overview:
            y_pt += 0.25 * lh_pt
            ov_tokens = tokenize_atomic(overview, default_weight="normal")
            ov_lines = wrap_knuth_plass(ov_tokens, measurer, legend_w_pt, legend_w_pt)
            for line_toks in ov_lines:
                draw_items.append((y_pt, 0.0, line_toks, None))
                y_pt += lh_pt
            y_pt += 0.30 * lh_pt
        else:
            y_pt += 0.28 * lh_pt

        # 3. Panel items with exact single-space separation and true hanging indent
        # Compute uniform or per-item hanging indent: ind = measured_width(label) + single space
        for idx_p, (lbl, body) in enumerate(panels):
            lbl_clean = lbl.strip()
            lbl_w_pt = measurer.measure_run_pt(lbl_clean, weight="bold", style="normal")
            ind_pt = lbl_w_pt + sp_pt * 1.15  # crisp single-space separation + exact hanging gutter
            body_w_pt = legend_w_pt - ind_pt
            body_tokens = tokenize_atomic(body, default_weight="normal")
            body_lines = wrap_knuth_plass(body_tokens, measurer, body_w_pt, body_w_pt)
            for li, line_toks in enumerate(body_lines):
                draw_items.append((y_pt, ind_pt, line_toks, lbl_clean if li == 0 else None))
                y_pt += lh_pt
            if idx_p < len(panels) - 1:
                y_pt += 0.30 * lh_pt

        legend_text_h_mm = y_pt / MM_TO_PT
        legend_block_h_mm = gap_above_hairline_mm + gap_hairline_to_title_mm + legend_text_h_mm + bottom_pad_mm
        total_h_mm = plot_h_mm + legend_block_h_mm

        # Resize figure canvas and remap all existing axes into the top [legend_block_h_mm/total_h_mm, 1.0] band
        scale_y = plot_h_mm / total_h_mm
        shift_y = legend_block_h_mm / total_h_mm
        fig.set_size_inches(width_mm * MM_TO_IN, total_h_mm * MM_TO_IN, forward=True)

        for ax in fig.axes:
            pos = ax.get_position()
            ax.set_position([pos.x0, shift_y + pos.y0 * scale_y, pos.width, pos.height * scale_y])

        # Remap any figure-level text or artists already added inside the plot region
        for txt in fig.texts:
            x0, y0 = txt.get_position()
            txt.set_position((x0, shift_y + y0 * scale_y))
        for ln in list(fig.lines):
            yd = np.asarray(ln.get_ydata(), dtype=np.float64)
            ln.set_ydata(shift_y + yd * scale_y)

        # Draw canonical #BDBDBD hairline (~2 mm above bold title)
        x_left_fig = MARGIN_LR_MM / width_mm
        x_right_fig = (width_mm - MARGIN_LR_MM) / width_mm
        hairline_y_mm = legend_block_h_mm - gap_above_hairline_mm
        hairline_y_fig = hairline_y_mm / total_h_mm
        fig.add_artist(mlines.Line2D(
            [x_left_fig, x_right_fig],
            [hairline_y_fig, hairline_y_fig],
            transform=fig.transFigure,
            color=PAL["hairline"],
            linewidth=0.45,
            solid_capstyle="butt",
        ))

        # Top baseline of title sits gap_hairline_to_title_mm below hairline
        title_top_mm = hairline_y_mm - gap_hairline_to_title_mm
        total_w_pt = width_mm * MM_TO_PT
        total_h_pt = total_h_mm * MM_TO_PT
        x_left_pt = MARGIN_LR_MM * MM_TO_PT
        title_top_pt = title_top_mm * MM_TO_PT

        # Render each line merging contiguous runs of identical (weight, style)
        # for native kerning, crisp PDF text selection, and zero bearing drift.
        for y_off_pt, ind_pt, line_toks, bold_lbl in draw_items:
            y_fig = (title_top_pt - y_off_pt) / total_h_pt
            if bold_lbl is not None:
                fig.text(
                    x_left_pt / total_w_pt,
                    y_fig,
                    bold_lbl,
                    fontsize=LEGEND_FS,
                    fontweight="bold",
                    fontstyle="normal",
                    fontfamily=FONT_FAMILY,
                    color=PAL["ink"],
                    ha="left",
                    va="top",
                )
            # Flatten line tokens into runs with inter-token spaces
            merged_runs: list[list[str]] = []  # [text, weight, style]
            for ti, tok in enumerate(line_toks):
                if ti > 0:
                    # Append space in default weight of the previous run if same, else normal
                    sp_wt = tok[0][1] if merged_runs and merged_runs[-1][1] == tok[0][1] else "normal"
                    if merged_runs and merged_runs[-1][1] == sp_wt and merged_runs[-1][2] == "normal":
                        merged_runs[-1][0] += " "
                    else:
                        merged_runs.append([" ", sp_wt, "normal"])
                for run_txt, run_wt, run_st in tok:
                    if merged_runs and merged_runs[-1][1] == run_wt and merged_runs[-1][2] == run_st:
                        merged_runs[-1][0] += run_txt
                    else:
                        merged_runs.append([run_txt, run_wt, run_st])

            cursor_x_pt = x_left_pt + ind_pt
            for seg_txt, seg_wt, seg_st in merged_runs:
                if not seg_txt:
                    continue
                seg_sp_pt = measurer.space_pt(seg_wt)
                if seg_txt == " ":
                    cursor_x_pt += seg_sp_pt
                    continue
                # Preserve exact leading/trailing spaces if any
                lead_sp = len(seg_txt) - len(seg_txt.lstrip(" "))
                trail_sp = len(seg_txt) - len(seg_txt.rstrip(" "))
                core = seg_txt.strip(" ")
                cursor_x_pt += lead_sp * seg_sp_pt
                if core:
                    fig.text(
                        cursor_x_pt / total_w_pt,
                        y_fig,
                        core,
                        fontsize=LEGEND_FS,
                        fontweight=seg_wt,
                        fontstyle=seg_st,
                        fontfamily=FONT_FAMILY,
                        color=PAL["ink"],
                        ha="left",
                        va="top",
                    )
                    cursor_x_pt += measurer.measure_run_pt(core, seg_wt, seg_st)
                cursor_x_pt += trail_sp * seg_sp_pt

        return total_h_mm
    finally:
        measurer.close()


def save_figure(fig: plt.Figure, stem: str) -> tuple[pathlib.Path, pathlib.Path]:
    """Save deterministic 320 DPI PNG + vector PDF inside workspaces/11_bridge_rna_biophysics/figures/."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIGURES_DIR / f"{stem}.png"
    pdf_path = FIGURES_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=DPI, facecolor=PAL["white"])
    fig.savefig(pdf_path, facecolor=PAL["white"])
    plt.close(fig)
    return png_path, pdf_path
