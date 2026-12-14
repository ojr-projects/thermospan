"""ThermoSpan: dual-strand thermodynamic scoring and two-channel bacterial off-target scanning for IS621 bridge RNAs."""

from .designer import SCOPE_NOTE, design_guides, design_guides_fasta, format_design_tsv
from .scanner import scan_fasta, scan_sequence
from .scorer import HeroScorer, load_frozen_models, make_canonical_brna177, score_guide

__all__ = [
    "HeroScorer",
    "SCOPE_NOTE",
    "design_guides",
    "design_guides_fasta",
    "format_design_tsv",
    "load_frozen_models",
    "make_canonical_brna177",
    "scan_fasta",
    "scan_sequence",
    "score_guide",
]
__version__ = "1.0.0"
