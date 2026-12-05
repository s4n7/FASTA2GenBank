"""Feature model, allowed feature keys, and validation against NCBI table2asn specs."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterator, List, Optional, Tuple, Union

from .provenance import Provenance

# Feature keys supported by the app (NCBI table2asn / INSDC feature keys).
FEATURE_TYPES: List[str] = [
    "source",
    "gene",
    "CDS",
    "exon",
    "intron",
    "mRNA",
    "5'UTR",
    "3'UTR",
    "tRNA",
    "rRNA",
    "ncRNA",
    "tmRNA",
    "misc_RNA",
    "regulatory",
    "operon",
    "misc_feature",
    "misc_binding",
    "protein_bind",
    "repeat_region",
    "mobile_element",
    "variation",
    "pseudogene",
    "sig_peptide",
    "mat_peptide",
    "transit_peptide",
    "propeptide",
    "stem_loop",
    "D-loop",
    "TATA_site",
    "polyA_site",
    "RBS",
    "terminator",
    "assembly_gap",
    "centromere",
    "telomere",
    "oriT",
]

# Every supported INSDC feature key remains eligible for transfer. The UI
# controls the default selection; this set is not a restriction on available
# annotation classes. The source feature is always retained separately.
TRANSFER_FEATURE_TYPES = frozenset(FEATURE_TYPES) - {"source"}


def normalize_transfer_feature_key(key: str) -> str:
    """Normalize common NCBI/INSDC spellings for selectable feature classes."""
    value = str(key or "").strip().replace("′", "'").replace("’", "'")
    value = value.replace(" ", "")
    aliases = {
        "5'utr": "5'UTR", "5utr": "5'UTR", "five_prime_utr": "5'UTR",
        "3'utr": "3'UTR", "3utr": "3'UTR", "three_prime_utr": "3'UTR",
        "cds": "CDS", "utr": "UTR", "exon": "exon", "intron": "intron", "gene": "gene",
    }
    return aliases.get(value.lower(), value)


def filter_transfer_features(ref_features: List[dict], selected_features: Optional[List[str]]) -> List[dict]:
    """Keep source plus only explicitly selected biological feature classes.

    The UI's default UTR selection includes both 5'UTR and 3'UTR. Any
    supported INSDC feature key can be selected; feature keys retain their
    original GenBank spelling in the returned records.
    """
    selected = {normalize_transfer_feature_key(key) for key in (selected_features or [])}
    if "UTR" in selected:
        selected.update({"5'UTR", "3'UTR"})
    out = []
    for feature in ref_features:
        key = normalize_transfer_feature_key(feature.get("key", ""))
        if key == "source" or key in selected:
            out.append(feature)
    return out

# Qualifiers that are meaningful per feature key (used as hints in the UI).
QUALIFIER_HINTS: Dict[str, List[str]] = {
    "source": ["organism", "mol_type", "strain", "chromosome", "db_xref"],
    "gene": ["gene", "locus_tag", "note"],
    "CDS": [
        "gene",
        "product",
        "protein_id",
        "translation",
        "note",
        "codon_start",
        "transl_table",
    ],
    "exon": ["gene", "number", "note"],
    "intron": ["gene", "number", "note"],
    "mRNA": ["gene", "product", "note"],
    "5'UTR": ["gene", "note"],
    "3'UTR": ["gene", "note"],
    "tRNA": ["gene", "product", "note"],
    "rRNA": ["gene", "product", "note"],
    "ncRNA": ["gene", "ncRNA_class", "product", "note"],
    "tmRNA": ["gene", "product", "note"],
    "misc_RNA": ["gene", "product", "note"],
    "regulatory": ["regulatory_class", "gene", "note"],
    "operon": ["operon", "gene", "note"],
    "misc_feature": ["gene", "note"],
    "misc_binding": ["bound_moiety", "gene", "note"],
    "protein_bind": ["bound_moiety", "gene", "note"],
    "repeat_region": ["rpt_type", "rpt_family", "note"],
    "mobile_element": ["mobile_element_type", "gene", "note"],
    "variation": ["note", "variation_id"],
    "pseudogene": ["gene", "pseudogene", "note"],
    "sig_peptide": ["gene", "note"],
    "mat_peptide": ["gene", "product", "note"],
    "transit_peptide": ["gene", "note"],
    "propeptide": ["gene", "product", "note"],
    "stem_loop": ["gene", "note"],
    "D-loop": ["gene", "note"],
    "TATA_site": ["gene", "note"],
    "polyA_site": ["gene", "note"],
    "RBS": ["gene", "note"],
    "terminator": ["gene", "note"],
    "assembly_gap": ["estimated_length", "gap_type", "linkage_evidence"],
    "centromere": ["note"],
    "telomere": ["note"],
    "oriT": ["gene", "note"],
}

# Source states describe where a feature came from.
SOURCE_STATES: List[str] = ["Transferred", "Predicted", "Manual"]


# A qualifier value is a single string, or a list of strings when the GenBank
# qualifier is repeated (e.g. several ``/db_xref`` or ``/EC_number`` lines).
QualifierValue = Union[str, List[str]]

# Qualifiers that INSDC allows at most once per feature.  A repeated, differing
# value for one of these is an error rather than something to silently drop.
SINGLE_VALUE_QUALIFIERS = frozenset(
    {
        "gene", "locus_tag", "product", "codon_start", "transl_table",
        "protein_id", "translation", "organism", "mol_type",
    }
)


def qualifier_values(value) -> List[str]:
    """Return every value of a qualifier as a list of strings.

    ``None`` yields ``[]``; a plain string yields a one-item list; a list or
    tuple yields one string per element (``None`` elements are skipped).
    """
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        out: List[str] = []
        for item in value:
            out.extend(qualifier_values(item))
        return out
    return [str(value)]


def first_qualifier(qualifiers: Dict, name: str, default: str = "") -> str:
    """Return the first value of qualifier *name* (or *default*)."""
    values = qualifier_values(qualifiers.get(name)) if qualifiers else []
    return values[0] if values else default


def iter_qualifier_items(qualifiers: Dict) -> Iterator[Tuple[str, str]]:
    """Yield ``(name, value)`` pairs, one per value, sorted by name.

    Repeated qualifiers yield several pairs with the same name, in their
    original value order.  Empty lists yield nothing; an empty string yields
    one empty value (matching the historical single-value behaviour).
    """
    for name in sorted(qualifiers or {}):
        for value in qualifier_values(qualifiers[name]):
            yield str(name), value


def add_qualifier_value(qualifiers: Dict, name: str, value: str) -> None:
    """Add *value* to *name*, turning it into a list if it is now repeated."""
    if name not in qualifiers:
        qualifiers[name] = value
        return
    existing = qualifier_values(qualifiers[name])
    existing.append(value)
    qualifiers[name] = existing[0] if len(existing) == 1 else existing


def clean_qualifiers(
    qualifiers: Dict,
    feature_key: str,
    *,
    projected: bool = False,
    preserve_repeats: bool = False,
) -> Dict[str, QualifierValue]:
    """Flatten GenBank qualifier values into single-line strings.

    Biopython returns repeatable qualifiers as lists.  By default (the
    historical behaviour) only the first value of each qualifier is kept.  With
    ``preserve_repeats=True`` every value is kept: a qualifier with one value
    stays a plain string and a repeated one becomes a list of strings.
    Reference translations are omitted for mapped CDS features because the
    submitted sequence may be partial or changed; table2asn can derive the
    correct translation instead.
    """

    def scalar(value) -> str:
        if value is None:
            return ""
        return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()

    def clean(value):
        if isinstance(value, (list, tuple)):
            if not preserve_repeats:
                return clean(value[0]) if value else ""
            items = [scalar(v) for v in qualifier_values(value)]
            if not items:
                return ""
            return items[0] if len(items) == 1 else items
        return scalar(value)

    cleaned = {str(key): clean(value) for key, value in qualifiers.items()}
    if projected and feature_key == "CDS":
        cleaned.pop("translation", None)
    return cleaned


@dataclass
class Feature:
    """A single feature table row (one qualifier per row in export).

    ``start``/``end`` are the outer 0-based half-open bounds. For a joined
    feature (multi-exon CDS or mRNA), ``parts`` holds the individual 0-based
    half-open intervals in transcription order. ``parts`` is empty for simple
    features.
    """

    key: str
    start: int  # 0-based half-open internal
    end: int    # 0-based half-open internal (exclusive)
    strand: int = 1  # 1 or -1
    source: str = "Manual"
    qualifiers: Dict[str, QualifierValue] = field(default_factory=dict)
    notes: str = ""
    parts: List[Tuple[int, int]] = field(default_factory=list)
    provenance: Optional[Provenance] = field(default=None)

    def intervals(self) -> List[Tuple[int, int]]:
        """Return the feature's intervals in transcription order."""
        return list(self.parts) if self.parts else [(self.start, self.end)]

    def is_valid(self, sequence_length: Optional[int] = None) -> List[str]:
        """Return a list of validation error messages (empty if valid).

        Parameters
        ----------
        sequence_length : int, optional
            If provided, feature coordinates are checked against sequence
            bounds (1..sequence_length in 1-based inclusive terms).
        """
        errors: List[str] = []
        if self.key not in FEATURE_TYPES:
            errors.append(f"Unknown feature key: {self.key}")
        if self.start < 0:
            errors.append("Start must be >= 0 (0-based internal).")
        if self.end <= self.start:
            errors.append("End must be greater than start.")
        if sequence_length is not None:
            if self.end > sequence_length:
                errors.append(
                    f"End ({self.end}) exceeds sequence length ({sequence_length})."
                )
        previous_part = None
        for part_start, part_end in self.parts:
            if part_start < 0:
                errors.append("Feature part start must be >= 0 (0-based internal).")
            if part_end <= part_start:
                errors.append("Feature part end must be greater than its start.")
            if part_start < self.start or part_end > self.end:
                errors.append("Joined feature parts must lie within the feature's outer coordinates.")
            if sequence_length is not None and part_end > sequence_length:
                errors.append(
                    f"Feature part end ({part_end}) exceeds sequence length "
                    f"({sequence_length})."
                )
            if previous_part is not None:
                prev_start, prev_end = previous_part
                if self.strand == 1 and part_start < prev_end:
                    errors.append("Joined feature parts overlap or are not in plus-strand order.")
                if self.strand == -1 and part_end > prev_start:
                    errors.append("Joined feature parts overlap or are not in minus-strand transcription order.")
            previous_part = (part_start, part_end)
        if self.parts and (
            min(ps for ps, _ in self.parts) != self.start
            or max(pe for _, pe in self.parts) != self.end
        ):
            errors.append("Joined feature outer coordinates must match the extent of its parts.")
        if self.strand not in (1, -1):
            errors.append("Strand must be 1 (plus) or -1 (minus).")
        for name in sorted(SINGLE_VALUE_QUALIFIERS & set(self.qualifiers)):
            distinct = set(qualifier_values(self.qualifiers[name]))
            if len(distinct) > 1:
                errors.append(
                    f"Qualifier /{name} may appear only once per feature "
                    f"(found {len(distinct)} different values)."
                )
        if self.source not in SOURCE_STATES:
            errors.append(f"Invalid source state: {self.source}")
        if self.key == "pseudogene" and "pseudo" not in self.qualifiers:
            errors.append("pseudogene features should carry qualifier pseudo=true.")
        return errors


def validate_table(
    features: List[Feature], seq_id: str, sequence_length: Optional[int] = None
) -> List[str]:
    """Validate a whole feature table. Returns error messages."""
    errors: List[str] = []
    if not features:
        errors.append("No features to validate.")
        return errors
    seen_keys = set()
    for feat in features:
        errors.extend(feat.is_valid(sequence_length=sequence_length))
        qualifier_key = tuple(
            sorted((name, tuple(qualifier_values(value))) for name, value in feat.qualifiers.items())
        )
        # Joined parts are part of a feature's identity: two isoforms with the
        # same outer bounds but different exon structures are not duplicates.
        key = (feat.key, feat.start, feat.end, feat.strand, tuple(feat.parts), qualifier_key)
        if key in seen_keys:
            errors.append(f"Duplicate feature: {feat.key} at {feat.start}-{feat.end}")
        seen_keys.add(key)
    return errors
