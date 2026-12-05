"""Molecule type detection from sequence evidence.

Distinguishes genomic DNA, mRNA, cDNA, RNA, plasmids and other sequence types
using composition and explicit qualifiers.  Molecule type is never inferred
from gene names.
"""

from __future__ import annotations

from typing import Optional, Set

# Molecule types understood by the app (INSDC-compatible).
MOLECULE_TYPES: Set[str] = frozenset(
    {
        "genomic DNA",
        "genomic RNA",
        "mRNA",
        "cDNA",
        "rRNA",
        "tRNA",
        "ncRNA",
        "tmRNA",
        "viral RNA",
        "plasmid DNA",
        "other DNA",
        "other RNA",
        "other",
    }
)

# Sequence composition can distinguish RNA-like from DNA-like alphabets, but
# cannot by itself establish genomic vs cDNA vs plasmid or transcript class.


def detect_molecule_type(
    sequence: str,
    qualifiers: Optional[dict] = None,
    reference_mol_type: Optional[str] = None,
) -> str:
    """Detect molecule type from sequence evidence.

    Priority:
    1. Explicit qualifier ``mol_type`` (user-provided or reference-derived).
    2. Reference record ``mol_type`` when available.
    3. Composition evidence: U-only suggests RNA; T-only suggests DNA.
       Sequence length is not sufficient to infer genomic/cDNA/plasmid status.

    Gene names are never used to infer molecule type.
    """
    qualifiers = qualifiers or {}

    if "mol_type" in qualifiers:
        value = str(qualifiers["mol_type"]).strip()
        if value:
            return value
    if reference_mol_type and str(reference_mol_type).strip():
        return str(reference_mol_type).strip()

    upper = sequence.upper()
    has_u = "U" in upper
    has_t = "T" in upper
    length = len(upper)

    if has_u and not has_t:
        return "other RNA"
    if has_t and not has_u:
        return "other DNA"
    # Mixed or fully ambiguous composition - report neutrally.
    return "other DNA"


def is_valid_molecule_type(value: str) -> bool:
    """Return True if *value* is a recognised molecule type."""
    return value in MOLECULE_TYPES
