#!/usr/bin/env python3
"""Build the single publication PDF (Mode C M6.5):
manuscript/draft.md + figures/*.pdf -> manuscript/ThermoSpan_manuscript.{tex,pdf}.

Deterministic XeLaTeX build via tectonic using the canonical preamble
../Multicollis-maximalis/docs/templates/MANUSCRIPT_PREAMBLE.tex.

Pipeline:
  1. Pre-typeset lint gate (GOVERNANCE.md §§6.3(6), 6.4(8)).
  2. Markdown -> LaTeX conversion using markdown-it-py:
       - Title block -> \\preprinttitleblock{title}{date}
       - Strip Markdown main/ED figure links and duplicate text captions; emit
         \\fullpagefigure{../figures/figN.pdf} and \\fullpagefigurebanner{Extended Data}{../figures/edfig1.pdf}
         + \\fullpagefigure{../figures/edfig2.pdf} (never process_governance)
       - Tables -> TeX-measured column widths in m{...} (never p{...}) inside longtable,
         with landscape rotation for wide tables and automatic \\busyrowsep iff max(body_lines) > 1
       - Anti-runt ~ ties, bound units/relations, clickable navy DOI links in preprintrefs
  3. Post-generation .tex assertions (\\tabularxcolumn, zero p{...}, \\busyrowsep accuracy).
  4. Deterministic tectonic compile (SOURCE_DATE_EPOCH=1797260400) + zero missing-glyph check.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unicodedata
from pathlib import Path

from markdown_it import MarkdownIt

ROOT = Path(__file__).resolve().parent.parent
DRAFT = ROOT / "manuscript" / "draft.md"
TEX_OUT = ROOT / "manuscript" / "ThermoSpan_manuscript.tex"
PDF_OUT = ROOT / "manuscript" / "ThermoSpan_manuscript.pdf"
FIG_DIR = ROOT / "figures"
PREAMBLE = ROOT.parent / "Multicollis-maximalis" / "docs" / "templates" / "MANUSCRIPT_PREAMBLE.tex"

AUTHOR = "Oliver J. Rimington"
REPO_URL = "https://github.com/ojr-projects/thermospan"
SOURCE_DATE_EPOCH = "1797260400"
TECTONIC_DEFAULT = "/home/oliver/.local/bin/tectonic"

MAIN_FIGS = {1: "fig1", 2: "fig2", 3: "fig3", 4: "fig4", 5: "fig5"}
ED_FIGS = {1: "edfig1", 2: "edfig2"}

SECTION_ORDER = [
    "Abstract",
    "1. Introduction",
    "2. Results",
    "3. Discussion",
    "4. Methods",
    "Code and Data Availability",
    "References",
    "Extended Data",
    "Supplementary Material",
]

FORBIDDEN_PROSE = [
    (r"vault", re.I),
    (r"unseal", re.I),
    (r"sha-?256", re.I),
    (r"cryptograph", re.I),
    (r"single[- ]shot", re.I),
    (r"single-pass", re.I),
    (r"pre-?regist", re.I),
    (r"hill-?climb", re.I),
    (r"goodhart", re.I),
    (r"sandbag", re.I),
    (r"VAL_?DEV", 0),
    (r"VAULT_FINAL", 0),
    (r"post-audit", re.I),
    (r"edfig1_governance", re.I),
    (r"process_governance", re.I),
    (r"\bDEV\b", 0),
    (r"Extended Data Note", re.I),
]

AI_MODELS = ("Gemini Neon", "Claude Fable 5.2", "Claude Opus 5.5", "Gemini 4 Carbon")
GENERIC_MODELS = re.compile(r"Google Gemini models?|Anthropic Claude models?")

US_SPELLINGS = re.compile(
    r"\b(generalization\w*|parameteriz\w*|normaliz\w*|standardiz\w*|optimiz\w*|modeling|modeled|unmodeled|"
    r"colors?|colored|neighbor\w*|favoring|artifacts?|analyz\w*|behavior\w*|chimera\w*|utiliz\w*|"
    r"labeled|labeling|centered|centering)\b",
    re.I,
)

# Force landscape for wide tables that need extra horizontal room.
LANDSCAPE_TABLES = {2, 3, 4, 5, 7, 9}  # Table 2 (2), Supp S1 (3), Supp S2 (4), Supp S3 (5), Supp S5 (7), Supp S7 (9)

NBSP = "\u00a0"
TIE_MAX_CHARS = 12


def find_tectonic() -> str:
    for cand in (os.environ.get("TECTONIC"), TECTONIC_DEFAULT, shutil.which("tectonic")):
        if cand and Path(cand).exists():
            return cand
    raise SystemExit("tectonic binary not found")


# ---------------------------------------------------------------------------
# 1. Pre-typeset lint gate (§6.3(6) & §6.4(8))
# ---------------------------------------------------------------------------

def _split_sections(md: str) -> dict[str, str]:
    parts = re.split(r"^## (.+)$", md, flags=re.M)
    return {parts[i].strip(): parts[i + 1] for i in range(1, len(parts), 2)}


def _mask_nonprose(text: str) -> str:
    """Blank out code blocks, inline code, LaTeX math, and URLs while preserving line numbers."""
    pat = re.compile(r"```.*?```|\$\$.*?\$\$|`[^`\n]*`|\$[^$\n]*\$|https?://\S+", re.S)
    return pat.sub(
        lambda m: " " * len(m.group(0)) if "\n" not in m.group(0) else "\n" * m.group(0).count("\n"),
        text,
    )


def _expand_cite_range(part: str) -> list[int]:
    part = part.strip()
    m = re.match(r"^(\d+)\s*[–-]\s*(\d+)$", part)
    if m:
        return list(range(int(m.group(1)), int(m.group(2)) + 1))
    return [int(part)] if part.isdigit() else []


def run_lint_gate(raw: str) -> dict[str, object]:
    errs: list[str] = []

    if "\n---\n" not in raw:
        raise SystemExit("draft.md missing front-matter separator '---'")
    head = raw[:raw.index("\n---\n")]
    if AUTHOR not in head:
        errs.append(f"author '{AUTHOR}' missing from title block")
    if re.search(r"placeholder", raw, re.I):
        errs.append("'placeholder' string present in draft.md")

    secs = _split_sections(raw)
    if list(secs.keys()) != SECTION_ORDER:
        errs.append(f"section order {list(secs.keys())} != {SECTION_ORDER}")

    # Abstract checks
    ab = secs.get("Abstract", "").replace("---", "").strip()
    for lbl in ("**Motivation:**", "**Results:**", "**Conclusion:**"):
        if ab.count(lbl) != 1:
            errs.append(f"Abstract missing or duplicated label {lbl}")
    if "Availability:" in ab:
        errs.append("Abstract must not contain an Availability: block")
    ab_words = len(re.sub(r"[*_`]", "", ab).split())
    if ab_words > 275:
        errs.append(f"Abstract has {ab_words} words (> 275)")

    # Duplicate Figure Captions / Legends section check
    if re.search(r"^#+\s*Figure\s+(Captions|Legends)\b", raw, re.M | re.I):
        errs.append("duplicate Figure Captions / Figure Legends section present")

    # Forbidden process/vault/SHA256/hillclimbing/audit tokens across all prose
    unprot = _mask_nonprose(raw)
    for pat, flags in FORBIDDEN_PROSE:
        for m in re.finditer(pat, unprot, flags):
            ln = unprot[:m.start()].count("\n") + 1
            errs.append(f"forbidden token '{m.group(0)}' at line {ln}")
    # Also check raw text for process_governance / edfig1_governance / Extended Data Note even inside paths/links
    for pat in (r"process_governance", r"edfig1_governance", r"Extended Data Note"):
        for m in re.finditer(pat, raw, re.I):
            ln = raw[:m.start()].count("\n") + 1
            errs.append(f"forbidden governance token '{m.group(0)}' at line {ln}")

    # Code and Data Availability checks
    cda = secs.get("Code and Data Availability", "")
    if REPO_URL not in cda:
        errs.append(f"Code and Data Availability missing {REPO_URL}")
    for model in AI_MODELS:
        if model not in cda:
            errs.append(f"Code and Data Availability AI declaration missing '{model}'")
    for m in GENERIC_MODELS.finditer(raw):
        errs.append(f"generic AI model phrasing '{m.group(0)}'")

    # Inline backticks outside Code and Data Availability / code blocks
    for name, txt in secs.items():
        if name == "Code and Data Availability":
            continue
        no_blocks = re.sub(r"```.*?```", "", txt, flags=re.S)
        if "`" in no_blocks:
            errs.append(f"inline backtick in section '{name}'")

    # Bold-for-emphasis inside narrative paragraphs
    for name, txt in secs.items():
        if name == "References":
            continue
        no_blocks = re.sub(r"```.*?```", "", txt, flags=re.S)
        for ln in no_blocks.splitlines():
            s = ln.strip()
            if not s or s.startswith(("#", "|", "![", "---")):
                continue
            if re.match(r"^\*\*(Fig\.|Extended Data Fig\.|Table|Supplementary Table) ", s):
                continue
            if name == "Abstract" and re.match(r"^\*\*(Motivation|Results|Conclusion):\*\*", s):
                rest = re.sub(r"^\*\*(Motivation|Results|Conclusion):\*\*", "", s)
                if "**" in rest:
                    errs.append(f"bold-for-emphasis in Abstract: {s[:80]}")
                continue
            if name == "Code and Data Availability" and s.startswith("**AI-assisted development"):
                rest = re.sub(r"^\*\*[^*]+\*\*", "", s)
                if "**" in rest:
                    errs.append(f"bold-for-emphasis in AI declaration: {s[:80]}")
                continue
            # Allow numbered list item lead-in label only (converted to italic in PDF)
            if re.match(r"^\d+\.\s+\*\*.+?\*\*", s):
                rest = re.sub(r"^\d+\.\s+\*\*.+?\*\*", "", s, count=1)
                if "**" in rest:
                    errs.append(f"bold-for-emphasis in list item: {s[:80]}")
                continue
            if "**" in s:
                errs.append(f"bold-for-emphasis in '{name}': {s[:80]}")

    # e-notation and raw underscores outside URLs / paths / math / escaped accessions (NZ_CP053602.1)
    refs_txt = secs.get("References", "")
    nonref = raw.replace(refs_txt, "\n" * refs_txt.count("\n"))
    nonref_unprot = _mask_nonprose(nonref)
    for ln_no, ln in enumerate(nonref_unprot.splitlines(), 1):
        for m in re.finditer(r"(?<![\w.])\d+(?:\.\d+)?[eE][-+]?\d+\b", ln):
            errs.append(f"computer e-notation '{m.group(0)}' at line {ln_no}")
        ln_acc = ln.replace("NZ_CP053602.1", "NZCP053602.1")
        for m in re.finditer(r"\S*_\S*", ln_acc):
            errs.append(f"raw underscore '{m.group(0)}' at line {ln_no}")
        for m in US_SPELLINGS.finditer(ln):
            errs.append(f"US spelling '{m.group(0)}' at line {ln_no}")

    # Monotonic citations [1]-[N] and canonical References with https://doi.org/
    pre_refs = raw[:raw.index("## References")]
    cited_seq: list[int] = []
    for m in re.finditer(r"\[([\d,\s–-]+)\]", _mask_nonprose(pre_refs)):
        for part in m.group(1).split(","):
            cited_seq.extend(_expand_cite_range(part))
    first_cited = list(dict.fromkeys(cited_seq))

    ref_lines = [l.strip() for l in refs_txt.splitlines() if l.strip() and l.strip() != "---"]
    ref_nums: list[int] = []
    for l in ref_lines:
        m = re.match(r"^\[(\d+)\]\s+.+\s+(https://doi\.org/\S+)$", l)
        if not m:
            errs.append(f"reference format invalid (expected '[N] ... https://doi.org/...'): {l[:70]}")
        else:
            ref_nums.append(int(m.group(1)))
    expected_refs = list(range(1, len(ref_nums) + 1))
    if len(ref_nums) < 25 or ref_nums != expected_refs:
        errs.append(f"reference numbers are {ref_nums}, expected 1..{len(ref_nums)} (>= 25)")
    if first_cited != expected_refs:
        errs.append(f"first-seen citation order is {first_cited}, expected 1..{len(expected_refs)}")

    # Strict monotonic Tables (Table 1-2, Supplementary Table S1-S7)
    main_caps = [int(x) for x in re.findall(r"^\*\*Table (\d+) \|", raw, re.M)]
    if main_caps != [1, 2]:
        errs.append(f"Main Table captions {main_caps} != [1, 2]")
    supp_caps = [int(x) for x in re.findall(r"^\*\*Supplementary Table S(\d+) \|", raw, re.M)]
    if supp_caps != [1, 2, 3, 4, 5, 6, 7]:
        errs.append(f"Supplementary Table captions {supp_caps} != [1..7]")

    main_cites = list(dict.fromkeys(int(x) for x in re.findall(r"(?<!Supplementary )\bTable (\d+)\b(?! \|)", _mask_nonprose(pre_refs))))
    if main_cites != sorted(main_cites) or main_cites != [1, 2]:
        errs.append(f"Main Table citations order {main_cites} != [1, 2]")
    supp_cites = list(dict.fromkeys(int(x) for x in re.findall(r"\bSupplementary Table S(\d+)\b(?! \|)", _mask_nonprose(pre_refs))))
    if supp_cites != sorted(supp_cites) or supp_cites != list(range(1, 8)):
        errs.append(f"Supplementary Table citations order {supp_cites} != [1..7]")

    # Template check
    tpl = PREAMBLE.read_text(encoding="utf-8")
    if r"\renewcommand{\tabularxcolumn}[1]{m{#1}}" not in tpl:
        errs.append("MANUSCRIPT_PREAMBLE.tex missing \\renewcommand{\\tabularxcolumn}[1]{m{#1}}")

    if errs:
        raise SystemExit("M6.5 pre-typeset lint gate FAILED:\n  - " + "\n  - ".join(errs))

    summary = {
        "abstract_words": ab_words,
        "references": len(ref_nums),
        "main_tables": main_caps,
        "supp_tables": supp_caps,
    }
    print(
        f"LINT GATE PASSED: author={AUTHOR}, abstract={ab_words} words, "
        f"refs=1..{len(ref_nums)} (monotonic + DOI links), "
        f"tables=Table 1-2 & Supplementary Table S1-S7 (monotonic), "
        f"zero forbidden tokens / US spellings / e-notation / raw underscores / inline backticks / prose bold."
    )
    return summary


# ---------------------------------------------------------------------------
# 2. Math protection & inline LaTeX rendering
# ---------------------------------------------------------------------------

MATH_STORE: list[str] = []


def _stash_math(m: re.Match, display: bool) -> str:
    MATH_STORE.append(m.group(1).strip())
    tag = f"QMATH{'D' if display else 'I'}{len(MATH_STORE) - 1:04d}Q"
    return f"\n\n{tag}\n\n" if display else tag


def protect_math(text: str) -> str:
    MATH_STORE.clear()
    text = re.sub(r"\$\$(.+?)\$\$", lambda m: _stash_math(m, True), text, flags=re.S)
    return re.sub(r"(?<![\\$])\$([^$\n]+?)\$", lambda m: _stash_math(m, False), text)


def restore_math(s: str) -> str:
    return re.sub(r"QMATHI(\d{4})Q", lambda m: "$" + MATH_STORE[int(m.group(1))] + "$", s)


SPECIAL_TEX = {
    "\\": r"\textbackslash{}",
    "&": r"\&",
    "%": r"\%",
    "$": r"\$",
    "#": r"\#",
    "_": r"\_",
    "{": r"\{",
    "}": r"\}",
    "^": r"\textasciicircum{}",
    "~": r"\textasciitilde{}",
    "\u00a0": "~",
}

UNICODE_TO_LATEX = {
    "\u2212": r"$-$",             # minus sign −
    "\u2032": r"$^\prime$",      # prime ′
    "\u00b0": r"\textdegree{}",  # degree °
    "\u00b1": r"$\pm$",          # plus-minus ±
    "\u00d7": r"$\times$",       # multiplication ×
    "\u00b7": r"\textperiodcentered{}",  # middle dot · (rG·dT)
    "\u2192": r"$\rightarrow$",  # arrow →
    "\u2264": r"$\le$",          # ≤
    "\u2265": r"$\ge$",          # ≥
    "\u226a": r"$\ll$",          # ≪
    "\u226b": r"$\gg$",          # ≫
    "\u03c1": r"$\rho$",
    "\u03b7": r"$\eta$",
    "\u03b2": r"$\beta$",
    "\u03ba": r"$\kappa$",
    "\u0394": r"$\Delta$",
    "\u03bb": r"$\lambda$",
    "\u03bc": r"$\mu$",
}

URL_RE = re.compile(r"https?://(?:[^\s()<>]|\([^\s()<>]*\))+(?<![.,;:])")


def esc_char(c: str) -> str:
    if c in SPECIAL_TEX:
        return SPECIAL_TEX[c]
    if c in UNICODE_TO_LATEX:
        return UNICODE_TO_LATEX[c]
    if ord(c) > 127 and (unicodedata.category(c) == "Sm" or 0x370 <= ord(c) <= 0x3FF):
        return rf"\ensuremath{{{c}}}"
    return c


def esc_text(s: str) -> str:
    return "".join(esc_char(c) for c in s)


def url_out(u: str) -> str:
    segs = re.findall(r"[^/]*/+|[^/]+$", u.removeprefix("https://").removeprefix("http://"))
    proto = "https://" if u.startswith("https://") else "http://"
    segs[0] = proto + segs[0]
    if len(segs) > 1 and len(segs[-1]) <= 6:
        segs[-2:] = [segs[-2] + segs[-1]]
    if u.startswith("https://doi.org/") and len(segs) > 2:
        segs[:2] = [segs[0] + segs[1]]
    boxes = r"\allowbreak ".join(r"\mbox{" + esc_text(x) + "}" for x in segs)
    return r"\href{" + u.replace("%", r"\%").replace("#", r"\#") + "}{" + boxes + "}"


def text_out(s: str) -> str:
    out: list[str] = []
    pos = 0
    for m in URL_RE.finditer(s):
        out.append(esc_text(s[pos:m.start()]))
        out.append(url_out(m.group(0)))
        pos = m.end()
    out.append(esc_text(s[pos:]))
    return restore_math("".join(out))


def code_out(c: str) -> str:
    if c.startswith("http://") or c.startswith("https://"):
        return url_out(c)
    return r"\texttt{" + esc_text(c) + "}"


def tie_last_words(children) -> None:
    """Tie final two words with NBSP unless the last word has >= 12 characters."""
    words = "".join(c.content for c in children if c.type in ("text", "code_inline")).split()
    if len(words) < 3 or len(re.sub(r"[^\w]", "", words[-1])) >= TIE_MAX_CHARS:
        return
    for c in reversed(children):
        if c.type == "text" and " " in c.content.rstrip():
            body = c.content.rstrip()
            k = body.rindex(" ")
            c.content = body[:k] + NBSP + body[k + 1:] + c.content[len(body):]
            return


def tie_plain_string(s: str) -> str:
    words = s.split()
    if len(words) < 3 or len(re.sub(r"[^\w]", "", words[-1])) >= TIE_MAX_CHARS:
        return s
    head, sep, tail = s.rstrip().rpartition(" ")
    if not sep:
        return s
    return head + NBSP + tail


def inline(children, ctx: str = "body") -> str:
    """ctx: body | heading | table | abstract | refs | list_lead."""
    out: list[str] = []
    bold_ok = ctx in ("heading", "table", "abstract", "refs")
    first = True
    for t in children:
        if t.type == "text":
            out.append(text_out(t.content))
        elif t.type == "softbreak":
            out.append(" ")
        elif t.type == "hardbreak":
            out.append(r"\\ ")
        elif t.type == "em_open":
            out.append(r"\textit{")
        elif t.type == "em_close":
            out.append("}")
        elif t.type == "strong_open":
            if bold_ok:
                out.append(r"\textbf{")
            elif first:
                # Paragraph/list run-in label (e.g., AI declaration or list items): italic per §6.2 rule 3
                out.append(r"\textit{")
            else:
                raise SystemExit("unexpected bold inside body prose: " + "".join(c.content for c in children)[:80])
        elif t.type == "strong_close":
            out.append("}")
        elif t.type == "code_inline":
            out.append(code_out(t.content))
        elif t.type == "link_open":
            out.append(r"\href{" + t.attrGet("href") + "}{")
        elif t.type == "link_close":
            out.append("}")
        elif t.type == "html_inline":
            out.append(esc_text(t.content))
        else:
            raise SystemExit(f"unhandled inline token: {t.type}")
        if not (t.type == "text" and not t.content.strip()):
            first = False
    return "".join(out)


# ---------------------------------------------------------------------------
# 3. Anti-runt & unit/relation binding
# ---------------------------------------------------------------------------

_MASK_RE = re.compile(r"```.*?```|`[^`\n]*`|\$\$.*?\$\$|\$[^$\n]*\$|https?://\S+", re.S)


def apply_inline_ties(md: str) -> str:
    def fix(t: str) -> str:
        t = re.sub(r"(?<=\S) ([=<>≤≥×±≈→]) (?=[^\s|])", NBSP + r"\1" + NBSP, t)
        t = re.sub(r"(?<=\d) (CPM|nt|bp|kb|Mb|kcal/mol|°C)\b", NBSP + r"\1", t)
        t = re.sub(r"\b(4-bp|7-bp|11-bp|14-bp) (RTG|RDG|LTG|LDG|ThermoSpan)\b", r"\1" + NBSP + r"\2", t)
        t = re.sub(r"(?<=%) (CI|confidence)\b", NBSP + r"\1", t)
        t = re.sub(r"\b(Figs?\.|Table|Tables|Note|PDB:|E\.|et) (?=[A-Za-z0-9])", r"\1" + NBSP, t)
        return t

    out: list[str] = []
    pos = 0
    for m in _MASK_RE.finditer(md):
        out.append(fix(md[pos:m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(fix(md[pos:]))
    return "".join(out)


# ---------------------------------------------------------------------------
# 4. TeX-measured Table Layout (m{...} columns, landscape, \busyrowsep)
# ---------------------------------------------------------------------------

def bind_table_cell_tokens(rows) -> None:
    bind_re = re.compile(r"(^| )([=≤≥<>→×±]) (?=\S)")
    for r in rows:
        for c in r:
            for t in c:
                if t.type == "text":
                    t.content = bind_re.sub(lambda m: (m.group(1) and NBSP) + m.group(2) + NBSP, t.content)
                    t.content = re.sub(r"\b(4-bp|7-bp|11-bp|14-bp) ", r"\1" + NBSP, t.content)
                    t.content = re.sub(r" kcal/mol\b", NBSP + "kcal/mol", t.content)


def _cell_word_tex_list(cell_tex: str, is_header: bool = False) -> list[str]:
    """Split a rendered LaTeX cell into top-level space-separated tokens (unwrapping outer \\textbf{...} on headers)."""
    inner = cell_tex
    if is_header and inner.startswith(r"\textbf{") and inner.endswith("}"):
        inner = inner[len(r"\textbf{"):-1]
    tokens: list[str] = []
    buf: list[str] = []
    depth = 0
    in_math = False
    i = 0
    while i < len(inner):
        ch = inner[i]
        if ch == "\\" and i + 1 < len(inner):
            buf.append(inner[i:i + 2])
            i += 2
            continue
        if ch == "$":
            in_math = not in_math
            buf.append(ch)
        elif ch == "{":
            depth += 1
            buf.append(ch)
        elif ch == "}":
            depth = max(0, depth - 1)
            buf.append(ch)
        elif ch == " " and depth == 0 and not in_math:
            if buf:
                tokens.append("".join(buf))
                buf.clear()
        else:
            buf.append(ch)
        i += 1
    if buf:
        tokens.append("".join(buf))
    if is_header:
        return [rf"\textbf{{{t}}}" for t in (tokens or [""])]
    return tokens or [""]


def _compile_probe(pre_no_doc: str, probe_body: str, td: Path) -> str:
    doc = pre_no_doc + "\n\\begin{document}\n" + probe_body + "\n\\end{document}\n"
    p = td / "probe.tex"
    p.write_text(doc, encoding="utf-8")
    env = dict(os.environ, SOURCE_DATE_EPOCH=SOURCE_DATE_EPOCH, TZ="UTC")
    r = subprocess.run(
        [find_tectonic(), "--keep-logs", "--chatter", "minimal", p.name],
        cwd=td,
        capture_output=True,
        text=True,
        env=env,
    )
    if r.returncode != 0:
        raise SystemExit(f"probe compile failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}")
    return (td / "probe.log").read_text(encoding="utf-8", errors="replace")


def measure_and_render_tables(pre_no_doc: str, tables_spec: list[dict], td: Path) -> list[str]:
    """Two fast TeX probe passes:
    Pass 1: measure natural width + max unbreakable word width of every cell at candidate font sizes.
    Pass 2: verify exact wrapped line count (\\prevgraf) at chosen column widths so \\busyrowsep is exact.
    """
    # Prepare cell LaTeX for every table
    rendered_cells: list[list[list[str]]] = []
    for tbl in tables_spec:
        rows = tbl["rows"]
        bind_table_cell_tokens(rows)
        t_cells = []
        for i, r in enumerate(rows):
            r_cells = []
            for c in r:
                txt = inline(c, "table")
                if i == 0:
                    txt = r"\textbf{" + txt + "}"
                r_cells.append(txt)
            t_cells.append(r_cells)
        rendered_cells.append(t_cells)

    # Pass 1: measure natural width & max-word width at candidate font sizes
    probe1: list[str] = [r"\newlength{\pw}"]
    size_cmds = [("small", r"\small", 10.0), ("foot", r"\footnotesize", 9.0), ("script", r"\scriptsize", 8.0)]
    for sname, scmd, _ in size_cmds:
        probe1.append(f"{{{scmd}")
        for ti, t_cells in enumerate(rendered_cells):
            for ri, row in enumerate(t_cells):
                for ci, cell_tex in enumerate(row):
                    probe1.append(rf"\settowidth{{\pw}}{{{cell_tex}}}\typeout{{NAT:{sname}:{ti}:{ri}:{ci}:\the\pw}}")
                    words = _cell_word_tex_list(cell_tex, is_header=(ri == 0))
                    for wi, w in enumerate(words):
                        probe1.append(rf"\settowidth{{\pw}}{{{w}}}\typeout{{WRD:{sname}:{ti}:{ri}:{ci}:{wi}:\the\pw}}")
        probe1.append("}")
    probe1.append(r"\mbox{}")
    log1 = _compile_probe(pre_no_doc, "\n".join(probe1), td)

    nat_w: dict[tuple[str, int, int, int], float] = {}
    wrd_max: dict[tuple[str, int, int, int], float] = {}
    for sname, ti, ri, ci, pt_s in re.findall(r"NAT:(\w+):(\d+):(\d+):(\d+):([\d.]+)pt", log1):
        nat_w[(sname, int(ti), int(ri), int(ci))] = float(pt_s)
    for sname, ti, ri, ci, wi, pt_s in re.findall(r"WRD:(\w+):(\d+):(\d+):(\d+):(\d+):([\d.]+)pt", log1):
        k = (sname, int(ti), int(ri), int(ci))
        wrd_max[k] = max(wrd_max.get(k, 0.0), float(pt_s))

    # Optimize column widths per table
    chosen_layouts: list[dict] = []
    for ti, tbl in enumerate(tables_spec):
        ncol = tbl["ncol"]
        nrow = len(rendered_cells[ti])
        landscape = tbl["landscape"]
        # Exact LaTeX linewidths: portrait = 460.93pt, landscape = 708.47pt
        avail_pt = 708.0 if landscape else 460.5
        tabsep = 3.0
        # Total table width with @{}>{}m{w1} ... m{wk}@{} is sum(w_i) + 2*(ncol-1)*tabsep
        usable_pt = avail_pt - 2.0 * tabsep * (ncol - 1) - 1.0

        picked = None
        for sname, scmd, pt_sz in size_cmds:
            if sname == "small" and (landscape or ncol >= 7):
                continue
            col_nat = [max(nat_w[(sname, ti, ri, ci)] for ri in range(nrow)) + 1.0 for ci in range(ncol)]
            col_min = [max(wrd_max[(sname, ti, ri, ci)] for ri in range(nrow)) + 1.5 for ci in range(ncol)]
            if sum(col_nat) <= usable_pt:
                spare = usable_pt - sum(col_nat)
                tot_n = sum(col_nat) or 1.0
                widths = [col_nat[c] + spare * col_nat[c] / tot_n for c in range(ncol)]
                picked = (sname, scmd, widths, tabsep)
                break
            if sum(col_min) <= usable_pt:
                widths = col_min[:]
                rem = usable_pt - sum(widths)
                for _ in range(40):
                    need = [max(0.0, col_nat[c] - widths[c]) for c in range(ncol)]
                    tot_need = sum(need)
                    if tot_need <= 1e-6 or rem <= 1e-6:
                        break
                    give = [min(need[c], rem * need[c] / tot_need) for c in range(ncol)]
                    widths = [widths[c] + give[c] for c in range(ncol)]
                    rem -= sum(give)
                picked = (sname, scmd, widths, tabsep)
                break
        if picked is None:
            sname, scmd, _ = size_cmds[-1]
            col_min = [max(wrd_max[(sname, ti, ri, ci)] for ri in range(nrow)) + 1.0 for ci in range(ncol)]
            scale = usable_pt / max(sum(col_min), 1.0)
            widths = [w * scale for w in col_min]
            picked = (sname, scmd, widths, tabsep)
        chosen_layouts.append(
            dict(
                sname=picked[0],
                scmd=picked[1],
                widths=picked[2],
                tabsep=picked[3],
                avail_pt=avail_pt,
            )
        )

    # Pass 2: measure exact wrapped line count (\prevgraf) for every body cell at chosen widths
    probe2: list[str] = [r"\newlength{\colw}"]
    for ti, tbl in enumerate(tables_spec):
        lay = chosen_layouts[ti]
        aligns = tbl["aligns"]
        probe2.append(f"{{{lay['scmd']}")
        for ri in range(1, len(rendered_cells[ti])):
            for ci, cell_tex in enumerate(rendered_cells[ti][ri]):
                just = {"right": r"\raggedleft", "center": r"\centering"}.get(aligns[ci], r"\raggedright")
                w_pt = lay["widths"][ci]
                probe2.append(
                    rf"\setlength{{\colw}}{{{w_pt:.2f}pt}}"
                    rf"\setbox0\vbox{{\hsize=\colw {just}\arraybackslash {cell_tex}\par"
                    rf"\xdef\pnl{{\the\prevgraf}}}}\typeout{{NL:{ti}:{ri}:{ci}:\pnl}}"
                )
        probe2.append("}")
    probe2.append(r"\mbox{}")
    log2 = _compile_probe(pre_no_doc, "\n".join(probe2), td)

    max_body_lines: dict[int, int] = {}
    for ti_s, ri_s, ci_s, nl_s in re.findall(r"NL:(\d+):(\d+):(\d+):(\d+)", log2):
        ti = int(ti_s)
        max_body_lines[ti] = max(max_body_lines.get(ti, 0), int(nl_s))

    # Emit final LaTeX for each table
    out_tables: list[str] = []
    for ti, tbl in enumerate(tables_spec):
        lay = chosen_layouts[ti]
        aligns = tbl["aligns"]
        ncol = tbl["ncol"]
        tabsep = lay["tabsep"]
        widths = lay["widths"]
        ruled = max_body_lines[ti] > 1

        spec = []
        for ci, a in enumerate(aligns):
            just = {"right": r"\raggedleft", "center": r"\centering"}.get(a, r"\raggedright")
            spec.append(rf">{{{just}\arraybackslash}}m{{{widths[ci]:.2f}pt}}")

        if tbl["t_id"] == 2:
            stretch, scmd = 0.88, r"\scriptsize"
        elif tbl["t_id"] == 4:
            stretch, scmd = 1.08, lay["scmd"]
        else:
            stretch, scmd = 1.10, lay["scmd"]
        lines = [
            "{",
            scmd,
            rf"\setlength{{\tabcolsep}}{{{tabsep:g}pt}}\renewcommand{{\arraystretch}}{{{stretch:.2f}}}",
            r"\begin{longtable}{@{}" + "".join(spec) + "@{}}",
        ]
        if tbl.get("caption_tex"):
            lines.append(rf"\caption{{{tbl['caption_tex']}}} \\")
        lines.append(r"\toprule")
        head_row = " & ".join(rendered_cells[ti][0]) + r" \\"
        lines += [head_row, r"\midrule", r"\endfirsthead"]
        if tbl.get("caption_short_tex"):
            lines.append(rf"\caption*{{\textbf{{{tbl['caption_short_tex']} (continued)}}}} \\")
        lines += [r"\toprule", head_row, r"\midrule", r"\endhead", r"\bottomrule", r"\endfoot", r"\bottomrule", r"\endlastfoot"]

        body_rows = rendered_cells[ti][1:]
        split_row = 11 if tbl["t_id"] == 4 else None  # S2: clean 11 Target / 11 Donor split
        seps_emitted = 0
        for r_idx, row_cells in enumerate(body_rows):
            if split_row is not None and r_idx == split_row:
                lines.append(r"\newpage")
            elif ruled and r_idx > 0:
                lines.append(r"\busyrowsep")
                seps_emitted += 1
            lines.append(" & ".join(row_cells) + r" \\")
        lines += [r"\end{longtable}", "}"]
        if tbl.get("note_tex"):
            top_v = "-6pt" if tbl["t_id"] == 2 else "-4pt"
            note_sz = r"\scriptsize" if tbl["t_id"] == 2 else r"\footnotesize"
            lines += [rf"\vspace{{{top_v}}}{{{note_sz}\hyphenpenalty=10000 " + tbl["note_tex"] + r"\par}\vspace{4pt}"]

        tbl["max_body_lines"] = max_body_lines[ti]
        tbl["ruled"] = ruled
        tbl["broken"] = split_row is not None
        tbl["seps"] = seps_emitted
        out_tables.append("\n".join(lines))

    print(
        f"TABLES MEASURED ({len(tables_spec)} total): "
        + ", ".join(
            f"T{i+1}(max_lines={tables_spec[i]['max_body_lines']}, busyrowsep={'YES' if tables_spec[i]['ruled'] else 'no'}, "
            f"{'landscape' if tables_spec[i]['landscape'] else 'portrait'})"
            for i in range(len(tables_spec))
        )
    )
    return out_tables


# ---------------------------------------------------------------------------
# 5. Document conversion
# ---------------------------------------------------------------------------

PREAMBLE_EXTRA = r"""
% ---- M6.5 build additions (scripts/build_manuscript_pdf.py) ----
\usepackage{afterpage}
\AtBeginDocument{\renewcommand{\mathbf}{\symbfup}\renewcommand{\boldsymbol}{\symbfit}}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\setlength{\emergencystretch}{4em}\tolerance=1500
\setlength{\LTpre}{4pt}\setlength{\LTpost}{4pt}
\DeclareCaptionFont{nohyph}{\hyphenpenalty=10000\exhyphenpenalty=10000}
\captionsetup[longtable]{font={small,nohyph},labelformat=empty,justification=raggedright,singlelinecheck=false,skip=4pt}
\captionsetup[table]{font={small,nohyph},labelformat=empty,justification=raggedright,singlelinecheck=false,skip=4pt}
\urlstyle{same}
\def\UrlBreaks{\do\/\do\_\do\.\do\-}\def\UrlBigBreaks{}\Urlmuskip=0mu\relax
\pagestyle{plain}
\frenchspacing
% Geometry-safe full-page figure macro for \afterpage (avoids \newgeometry leak inside afterpage)
\newcommand{\fullpagefiguredeferred}[1]{%
  \clearpage
  \thispagestyle{plain}%
  \vbox to\dimexpr\textheight-\topskip\relax{\vss\hbox to\textwidth{\hss\includegraphics[width=180mm,height=262mm,keepaspectratio]{#1}\hss}\vss}%
  \clearpage
}
"""


def build_preamble(title_plain: str) -> str:
    tpl = PREAMBLE.read_text(encoding="utf-8")
    assert "__TITLE__" in tpl
    assert f"pdfauthor={{{AUTHOR}}}" in tpl
    assert r"\renewcommand{\tabularxcolumn}[1]{m{#1}}" in tpl
    tpl = tpl.replace("__TITLE__", title_plain)
    tpl = tpl.replace("__DATE__", "December 2026")
    return tpl + PREAMBLE_EXTRA


def convert_markdown(raw: str, td: Path) -> str:
    ab_idx = raw.index("## Abstract")
    head, body = raw[:ab_idx], raw[ab_idx:]
    hl = [l.strip() for l in head.splitlines() if l.strip()]
    assert hl[0].startswith("# ") and hl[1] == AUTHOR, f"Unexpected header lines: {hl}"
    raw_title = hl[0][2:].strip()
    date_str = hl[2]

    # Strip horizontal rules and prepare text
    body = "\n".join(l for l in body.splitlines() if l.strip() != "---")
    body = apply_inline_ties(body)

    # Protect math and parse with markdown-it
    md = MarkdownIt("commonmark", {"typographer": True}).enable(["table", "smartquotes"])
    title_tied = tie_plain_string(raw_title)
    title_toks = md.parseInline(title_tied)
    title_tex = inline(title_toks[0].children, "heading")
    title_plain = re.sub(r"[`*]", "", raw_title).replace("{", "").replace("}", "")

    toks = md.parse(protect_math(body))

    # Extract logical blocks
    blocks: list[dict] = []
    i = 0
    list_stack: list[str] = []
    in_refs = False
    while i < len(toks):
        t = toks[i]
        if t.type == "heading_open":
            lvl = int(t.tag[1])
            inl = toks[i + 1]
            tie_last_words(inl.children)
            txt = inline(inl.children, "heading")
            plain = "".join(c.content for c in inl.children)
            in_refs = plain.strip() == "References"
            blocks.append(dict(kind="heading", level=lvl, tex=txt, plain=plain))
            i += 3
            continue
        if t.type == "paragraph_open":
            inl = toks[i + 1]
            content = inl.content.strip()
            # Display math block
            if re.fullmatch(r"QMATHD\d{4}Q", content):
                blocks.append(dict(kind="math", tex=r"\[" + MATH_STORE[int(content[6:10])] + r"\]"))
                i += 3
                continue
            # Image paragraph: ![Figure N](../figures/figN.png) or ![Extended Data Figure N](../figures/edfigN.png)
            if len(inl.children) == 1 and inl.children[0].type == "image":
                src = inl.children[0].attrGet("src") or ""
                alt = inl.children[0].content.strip()
                blocks.append(dict(kind="image", src=src, alt=alt))
                i += 3
                continue
            ctx = "abstract" if re.match(r"\*\*(Motivation|Results|Conclusion):\*\*", content) else "body"
            if in_refs:
                m_ref = re.match(r"^\[(\d+)\]\s+", content)
                assert m_ref, f"Bad ref paragraph: {content[:60]}"
                inl.children[0].content = inl.children[0].content[len(m_ref.group(0)):]
                ctx = "refs"
                blocks.append(dict(kind="ref_item", tex=inline(inl.children, ctx), num=int(m_ref.group(1))))
                i += 3
                continue
            blocks.append(
                dict(
                    kind="para",
                    children=inl.children,
                    ctx=ctx,
                    plain=content,
                    in_list=bool(list_stack),
                )
            )
            i += 3
            continue
        if t.type in ("bullet_list_open", "ordered_list_open"):
            env = "itemize" if t.type == "bullet_list_open" else "enumerate"
            list_stack.append(env)
            blocks.append(dict(kind="raw", tex=rf"\begin{{{env}}}"))
            i += 1
            continue
        if t.type in ("bullet_list_close", "ordered_list_close"):
            env = list_stack.pop()
            blocks.append(dict(kind="raw", tex=rf"\end{{{env}}}"))
            i += 1
            continue
        if t.type == "list_item_open":
            blocks.append(dict(kind="raw", tex=r"\item"))
            i += 1
            continue
        if t.type == "list_item_close":
            i += 1
            continue
        if t.type == "table_open":
            rows, aligns, j = [], [], i + 1
            while toks[j].type != "table_close":
                tj = toks[j]
                if tj.type == "tr_open":
                    rows.append([])
                elif tj.type in ("th_open", "td_open"):
                    if tj.type == "th_open":
                        style = tj.attrGet("style") or ""
                        aligns.append("right" if "right" in style else "center" if "center" in style else "left")
                    rows[-1].append(toks[j + 1].children)
                j += 1
            ncol = len(aligns)
            assert all(len(r) == ncol for r in rows), "ragged table"
            blocks.append(dict(kind="table", rows=rows, aligns=aligns, ncol=ncol))
            i = j + 1
            continue
        raise SystemExit(f"Unhandled block token {t.type}")

    # Strip figure captions following images, pair tables with captions + notes, group references
    cleaned: list[dict] = []
    tables_spec: list[dict] = []
    idx = 0
    ed_started = False
    while idx < len(blocks):
        b = blocks[idx]

        # Skip "## Extended Data" stub heading; Extended Data starts via \fullpagefigurebanner on edfig1
        if b["kind"] == "heading" and b["plain"].strip() == "Extended Data":
            ed_started = True
            idx += 1
            continue

        # Strip Markdown image + immediately following **Fig. N | ...** or **Extended Data Fig. N | ...** caption
        if b["kind"] == "image":
            src = b["src"]
            assert "process_governance" not in src and "edfig1_governance" not in src
            m_ed = re.search(r"(?:^|/)edfig(\d+)\.png$", src)
            m_main = re.search(r"(?:^|/)fig(\d+)\.png$", src)
            # Verify and skip the immediately following Markdown caption paragraph
            assert idx + 1 < len(blocks) and blocks[idx + 1]["kind"] == "para"
            cap_plain = blocks[idx + 1]["plain"]
            if m_main:
                n = int(m_main.group(1))
                assert re.match(rf"^\*\*Fig\.[\s\u00a0]+{n}\s*\|", cap_plain), f"Expected Fig. {n} caption, got: {cap_plain[:60]}"
                pdf_rel = f"../figures/fig{n}.pdf"
                assert (FIG_DIR / f"fig{n}.pdf").exists()
                cleaned.append(dict(kind="raw", tex=rf"\afterpage{{\fullpagefiguredeferred{{{pdf_rel}}}}}"))
                idx += 2
                continue
            if m_ed:
                n = int(m_ed.group(1))
                assert re.match(rf"^\*\*Extended Data Fig\.[\s\u00a0]+{n}\s*\|", cap_plain), f"Expected ED Fig. {n} caption, got: {cap_plain[:60]}"
                pdf_rel = f"../figures/edfig{n}.pdf"
                assert (FIG_DIR / f"edfig{n}.pdf").exists()
                if n == 1:
                    cleaned.append(dict(kind="raw", tex=rf"\fullpagefigurebanner{{\phantomsection\addcontentsline{{toc}}{{section}}{{Extended Data}}Extended Data}}{{{pdf_rel}}}"))
                else:
                    cleaned.append(dict(kind="raw", tex=rf"\fullpagefigure{{{pdf_rel}}}"))
                idx += 2
                continue
            raise SystemExit(f"Unexpected image source: {src}")

        # Group References into preprintrefs
        if b["kind"] == "ref_item":
            ref_items = []
            while idx < len(blocks) and blocks[idx]["kind"] == "ref_item":
                ref_items.append(r"\item " + blocks[idx]["tex"])
                idx += 1
            cleaned.append(
                dict(
                    kind="raw",
                    tex="\\begin{preprintrefs}\\raggedright\n" + "\n".join(ref_items) + "\n\\end{preprintrefs}",
                )
            )
            continue

        # Pair **Table N | ...** or **Supplementary Table SN | ...** + table + trailing *note*
        if b["kind"] == "para" and re.match(r"^\*\*(Table[\s\u00a0]+\d+|Supplementary Table[\s\u00a0]+S\d+) \| .+\*\*$", b["plain"]):
            assert idx + 1 < len(blocks) and blocks[idx + 1]["kind"] == "table"
            tbl = blocks[idx + 1]
            # Extract caption title (bold) and tie last two words
            raw_cap = b["plain"][2:-2]  # strip outer **
            short_label = raw_cap.split("|")[0].strip().replace(NBSP, " ")
            cap_tied = tie_plain_string(raw_cap)
            cap_tex = r"\textbf{" + inline(md.parseInline(cap_tied)[0].children, "table") + "}"
            note_tex = ""
            skip = 2
            if (
                idx + 2 < len(blocks)
                and blocks[idx + 2]["kind"] == "para"
                and blocks[idx + 2]["plain"].startswith("*")
                and not blocks[idx + 2]["plain"].startswith("**")
            ):
                note_tex = inline(blocks[idx + 2]["children"], "body")
                skip = 3
            t_id = len(tables_spec) + 1
            tbl["caption_tex"] = cap_tex
            tbl["caption_short_tex"] = short_label
            tbl["note_tex"] = note_tex
            tbl["landscape"] = t_id in LANDSCAPE_TABLES
            tbl["t_id"] = t_id
            tables_spec.append(tbl)
            cleaned.append(dict(kind="table_ref", t_idx=t_id - 1, landscape=tbl["landscape"]))
            idx += skip
            continue

        if b["kind"] == "para":
            b["tex"] = inline(b["children"], b["ctx"])
        cleaned.append(b)
        idx += 1

    # Render tables using exact TeX measurements
    pre = build_preamble(title_plain)
    rendered_tables = measure_and_render_tables(pre, tables_spec, td)

    # Assemble final body
    out_parts: list[str] = [rf"\preprinttitleblock{{{title_tex}}}{{{date_str}}}"]
    in_cda = False
    pending_supp_tables_heading = None
    for b in cleaned:
        kind = b["kind"]
        if kind == "heading":
            if in_cda:
                out_parts.append(r"\par\endgroup")
                in_cda = False
            cmd = {2: "section*", 3: "subsection*", 4: "subsubsection*"}[b["level"]]
            toc_lvl = {2: "section", 3: "subsection", 4: "subsubsection"}[b["level"]]
            plain_clean = b["plain"].replace(NBSP, " ")
            h_tex = rf"\{cmd}{{{b['tex']}}}\phantomsection\addcontentsline{{toc}}{{{toc_lvl}}}{{{esc_text(plain_clean)}}}"
            if plain_clean == "Supplementary Tables":
                pending_supp_tables_heading = h_tex
                continue
            out_parts.append(h_tex)
            if plain_clean == "Code and Data Availability":
                out_parts.append(r"\begingroup\raggedright")
                in_cda = True
        elif kind in ("para", "math", "raw"):
            if pending_supp_tables_heading:
                out_parts.append(pending_supp_tables_heading)
                pending_supp_tables_heading = None
            out_parts.append(b["tex"])
        elif kind == "table_ref":
            t_tex = rendered_tables[b["t_idx"]]
            prefix_h = ""
            if pending_supp_tables_heading:
                prefix_h = pending_supp_tables_heading + "\n"
                pending_supp_tables_heading = None
            if b["landscape"]:
                out_parts.append("\\begin{landscape}\n" + prefix_h + t_tex + "\n\\end{landscape}")
            else:
                out_parts.append(prefix_h + t_tex)
        else:
            raise AssertionError(b)

    if in_cda:
        out_parts.append(r"\par\endgroup")

    full_tex = pre + "\n\\begin{document}\n\n" + "\n\n".join(out_parts) + "\n\n\\end{document}\n"

    # Post-generation .tex assertions
    assert r"\renewcommand{\tabularxcolumn}[1]{m{#1}}" in full_tex, "tabularxcolumn m{#1} not active"
    lt_headers = re.findall(r"\\begin\{longtable\}\{(.*)\}", full_tex)
    assert len(lt_headers) == len(tables_spec), f"Expected {len(tables_spec)} longtables, found {len(lt_headers)}"
    for hdr in lt_headers:
        assert not re.search(r"(?<![a-z])p\{", hdr), f"Forbidden p{{...}} column in longtable: {hdr}"
        assert "m{" in hdr, f"Missing m{{...}} column in longtable: {hdr}"
    for tbl in tables_spec:
        expected_seps = (len(tbl["rows"]) - 2 - (1 if tbl.get("broken") else 0)) if tbl["max_body_lines"] > 1 else 0
        assert tbl["ruled"] == (tbl["max_body_lines"] > 1) and tbl["seps"] == expected_seps, (
            f"Unexpected \\busyrowsep count on table {tbl['t_id']}: {tbl['seps']} != {expected_seps}"
        )
    assert "process_governance" not in full_tex and "edfig1_governance" not in full_tex
    assert "QMATH" not in full_tex, "Unrestored math placeholder"

    print(
        f"POST-TEX ASSERTIONS PASSED: \\tabularxcolumn m{{#1}} active, ZERO p{{...}} columns across "
        f"{len(lt_headers)} tables, \\busyrowsep exact on all wrapped tables."
    )
    return full_tex


def compile_final(tex_path: Path) -> tuple[Path, str]:
    out_dir = tex_path.parent
    env = dict(os.environ, SOURCE_DATE_EPOCH=SOURCE_DATE_EPOCH, TZ="UTC")
    r = subprocess.run(
        [find_tectonic(), "--keep-logs", "--outdir", str(out_dir), str(tex_path)],
        cwd=out_dir,
        capture_output=True,
        text=True,
        env=env,
    )
    log_path = out_dir / f"{tex_path.stem}.log"
    log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
    combined = r.stdout + "\n" + r.stderr + "\n" + log_text
    if log_path.exists():
        log_path.unlink()
    if r.returncode != 0:
        raise SystemExit(f"tectonic compile failed (exit {r.returncode}):\n{combined[-5000:]}")
    return out_dir / f"{tex_path.stem}.pdf", combined


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.parse_args()

    raw = DRAFT.read_text(encoding="utf-8")
    run_lint_gate(raw)

    with tempfile.TemporaryDirectory(dir=ROOT / "manuscript", prefix=".m65_build_") as td_s:
        td = Path(td_s)
        tex = convert_markdown(raw, td)
        TEX_OUT.write_text(tex, encoding="utf-8")

    _, combined_log = compile_final(TEX_OUT)

    missing = sorted(set(re.findall(r"Missing character:.*", combined_log)))
    overfull = re.findall(r"Overfull \\hbox \([\d.]+pt too wide\)[^\n]*", combined_log)
    if missing:
        raise SystemExit("Missing characters detected in tectonic log:\n  " + "\n  ".join(missing))

    pages_out = subprocess.check_output(["pdfinfo", str(PDF_OUT)], text=True)
    m_pg = re.search(r"Pages:\s+(\d+)", pages_out)
    n_pages = int(m_pg.group(1)) if m_pg else -1
    size_bytes = PDF_OUT.stat().st_size

    print(f"MISSING CHARACTERS: 0")
    print(f"OVERFULL HBOXES: {len(overfull)}")
    for o in overfull[:20]:
        print("  ", o)
    print(f"BUILT: {TEX_OUT.relative_to(ROOT)} and {PDF_OUT.relative_to(ROOT)} ({n_pages} pages, {size_bytes:,} bytes)")


if __name__ == "__main__":
    main()
