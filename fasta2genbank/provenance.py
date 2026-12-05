"""Annotation provenance tracking.

Tracks the source of each transferred annotation so users can see how much
computational evidence supports it.  No gene- or organism-specific
assumptions are made; provenance is purely evidence-based.

IMPORTANT: every level below describes *computational* support only (sequence
alignment between the submitted sequence and a reference record, plus
in-silico checks such as translation).  None of them means that a feature has
been experimentally or biologically verified.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

# Evidence levels, from strongest to weakest computational support.
ALIGNMENT_SUPPORTED = "alignment_supported"    # whole feature maps through the alignment with high identity
PARTIALLY_SUPPORTED = "partially_supported"    # only part of the feature is covered, or a boundary is unaligned
INFERRED = "inferred"                          # derived by FASTA2GenBank from alignment structure (introns, UTRs ...)
NO_ALIGNMENT_SUPPORT = "no_alignment_support"  # no supporting alignment (user-entered or source-only)

# Backward-compatible names.  The *values* are the honest labels above; the
# old spellings "verified" / "partial" / "unverified" are still accepted on
# input (see ``normalize_evidence_level``) but are never produced.
VERIFIED = ALIGNMENT_SUPPORTED      # deprecated alias: alignment support, NOT biological verification
PARTIAL = PARTIALLY_SUPPORTED       # deprecated alias
UNVERIFIED = NO_ALIGNMENT_SUPPORT   # deprecated alias

LEGACY_EVIDENCE_LEVELS = {
    "verified": ALIGNMENT_SUPPORTED,
    "partial": PARTIALLY_SUPPORTED,
    "unverified": NO_ALIGNMENT_SUPPORT,
}
EVIDENCE_LEVELS = frozenset(
    {ALIGNMENT_SUPPORTED, PARTIALLY_SUPPORTED, INFERRED, NO_ALIGNMENT_SUPPORT}
)


def normalize_evidence_level(value) -> str:
    """Map any accepted spelling (including legacy ones) to a current level.

    Unknown values fall back to ``NO_ALIGNMENT_SUPPORT`` rather than raising,
    so an unrecognised label can never be read as stronger evidence.
    """
    text = str(value or "").strip().lower()
    text = LEGACY_EVIDENCE_LEVELS.get(text, text)
    return text if text in EVIDENCE_LEVELS else NO_ALIGNMENT_SUPPORT


@dataclass
class Provenance:
    """Evidence trail for a transferred feature."""

    reference_accession: str = ""
    database: str = ""  # e.g. "ncbi_gene", "ncbi_nucleotide"
    alignment_coverage: Optional[float] = None  # 0.0-1.0 of query covered
    alignment_identity: Optional[float] = None  # 0.0-1.0 identity over aligned bases
    orientation: Optional[str] = None  # "forward", "reverse", "unknown"
    evidence_level: str = NO_ALIGNMENT_SUPPORT
    partial: bool = False  # feature extends beyond the aligned region
    notes: str = ""

    def __post_init__(self) -> None:
        self.evidence_level = normalize_evidence_level(self.evidence_level)

    def to_qualifiers(self) -> dict:
        """Convert provenance to a minimal set of GenBank qualifiers.

        Only adds fields that are meaningful and non-empty so the output stays
        clean.  The full provenance record is kept on the Feature object for
        programmatic access.
        """
        qualifiers: dict = {}
        if self.reference_accession:
            qualifiers["db_xref"] = f"ref:{self.reference_accession}"
        if self.notes:
            qualifiers["note"] = self.notes
        return qualifiers

    def summary_note(self) -> str:
        """Return a concise, export-safe evidence trail for this annotation."""
        fields = [f"FASTA2GenBank evidence={self.evidence_level}"]
        if self.reference_accession:
            fields.append(f"reference={self.reference_accession}")
        if self.database:
            fields.append(f"database={self.database}")
        if self.alignment_identity is not None:
            fields.append(f"identity={self.alignment_identity:.3f}")
        if self.alignment_coverage is not None:
            fields.append(f"query_coverage={self.alignment_coverage:.3f}")
        if self.orientation:
            fields.append(f"orientation={self.orientation}")
        if self.partial:
            fields.append("feature_partial=true")
        if self.notes:
            fields.append(self.notes)
        return "; ".join(fields)
