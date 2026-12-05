"""Convert features to and from the editable review table.

The Streamlit data editor works with one row per qualifier. These helpers keep
that flat representation in sync with :class:`~fasta2genbank.features.Feature`
objects, including joined features (multi-exon CDS/mRNA) and every qualifier.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import re

import pandas as pd

from .features import (
    SINGLE_VALUE_QUALIFIERS,
    Feature,
    add_qualifier_value,
    iter_qualifier_items,
    qualifier_values,
)
from .provenance import (
    EVIDENCE_LEVELS,
    LEGACY_EVIDENCE_LEVELS,
    NO_ALIGNMENT_SUPPORT,
    Provenance,
)

# Tokens that can name an evidence level in a provenance cell (current labels
# plus the legacy spellings, which are mapped to current levels on read).
_EVIDENCE_TOKENS = frozenset(EVIDENCE_LEVELS) | frozenset(LEGACY_EVIDENCE_LEVELS)

JOIN_COLUMN = "Join"
PROVENANCE_COLUMN = "Provenance"
EDITOR_COLUMNS: List[str] = [
    "Key",
    "Start (1-based)",
    "End",
    "Strand",
    "Source",
    JOIN_COLUMN,
    PROVENANCE_COLUMN,
    "Qualifier",
    "Value",
]


def encode_parts(parts: List[Tuple[int, int]]) -> str:
    """Encode joined-feature intervals as ``start-end;start-end`` (1-based)."""
    return ";".join(f"{start + 1}-{end}" for start, end in parts)


def decode_parts(value) -> List[Tuple[int, int]]:
    """Decode a ``start-end;start-end`` string back into 0-based intervals."""
    if is_blank(value):
        return []
    parts: List[Tuple[int, int]] = []
    for token in str(value).split(";"):
        token = token.strip()
        if not token or "-" not in token:
            return []
        raw_start, raw_end = token.split("-", 1)
        try:
            start = int(raw_start)
            end = int(raw_end)
        except ValueError:
            return []
        if start < 1 or end < start:
            return []
        parts.append((start - 1, end))
    return parts


def features_to_rows(features: List[Feature]) -> List[dict]:
    """Expand features into one editor row per qualifier."""
    rows: List[dict] = []
    for feature in features:
        base = {
            "Key": feature.key,
            "Start (1-based)": feature.start + 1,
            "End": feature.end,
            "Strand": "+" if feature.strand == 1 else "-",
            "Source": feature.source,
            JOIN_COLUMN: encode_parts(feature.parts),
            PROVENANCE_COLUMN: _provenance_to_cell(feature.provenance),
        }
        items = list(iter_qualifier_items(feature.qualifiers))
        if items:
            # One row per value, so repeated qualifiers (db_xref, EC_number ...)
            # appear as several rows with the same name.
            for name, value in items:
                rows.append({**base, "Qualifier": name, "Value": value})
        else:
            rows.append({**base, "Qualifier": "", "Value": ""})
    return rows


def _provenance_to_cell(provenance: Optional[Provenance]) -> str:
    """Render provenance as a short editor cell string."""
    if provenance is None:
        return ""
    parts = [provenance.evidence_level]
    if provenance.alignment_identity is not None:
        parts.append(f"id={provenance.alignment_identity:.0%}")
    if provenance.alignment_coverage is not None:
        parts.append(f"cov={provenance.alignment_coverage:.0%}")
    if provenance.partial:
        parts.append("partial")
    if provenance.reference_accession:
        parts.append(f"ref={provenance.reference_accession}")
    if provenance.orientation:
        parts.append(f"orientation={provenance.orientation}")
    if provenance.database:
        parts.append(f"db={provenance.database}")
    return " | ".join(parts)


def _provenance_from_cell(value: str) -> Optional[Provenance]:
    """Parse a provenance cell string back into a Provenance object."""
    if not value or not str(value).strip():
        return None
    text = str(value).strip()
    tokens = [token.strip() for token in text.split(" | ")]
    level = next((token for token in tokens if token in _EVIDENCE_TOKENS), NO_ALIGNMENT_SUPPORT)
    values = {}
    for token in tokens:
        if "=" in token:
            key, raw = token.split("=", 1)
            values[key.strip()] = raw.strip()
    def fraction(key):
        raw = values.get(key, "")
        if not raw:
            return None
        try:
            return float(raw.rstrip("%")) / (100 if raw.endswith("%") else 1)
        except ValueError:
            return None
    return Provenance(
        evidence_level=level,
        alignment_identity=fraction("id"),
        alignment_coverage=fraction("cov"),
        partial="partial" in tokens,
        reference_accession=values.get("ref", ""),
        orientation=values.get("orientation"),
        database=values.get("db", ""),
    )


def is_blank(value) -> bool:
    """Return true for missing editor cells (None, NaN, or whitespace)."""
    if value is None:
        return True
    if isinstance(value, float) and pd.isna(value):
        return True
    return not str(value).strip()


def _whole_number(value) -> int:
    """Parse a coordinate and reject fractional values instead of truncating."""
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError("coordinates must be whole numbers.") from exc
    if not number.is_integer():
        raise ValueError("coordinates must be whole numbers.")
    return int(number)


def rows_to_features(
    frame: pd.DataFrame,
    seq_id: str,
) -> Tuple[List[Feature], List[str]]:
    """Group editor rows back into features, preserving qualifiers and joins."""
    grouped: Dict[tuple, Feature] = {}
    order: List[tuple] = []
    errors: List[str] = []

    for row in frame.to_dict("records"):
        key = row.get("Key")
        if is_blank(key):
            continue
        start = row.get("Start (1-based)")
        end = row.get("End")
        if is_blank(start) or is_blank(end):
            errors.append(f"{seq_id}: a feature is missing its start or end coordinate.")
            continue
        try:
            start_int = _whole_number(start)
            end_int = _whole_number(end)
        except ValueError:
            errors.append(f"{seq_id}: coordinates must be whole numbers.")
            continue
        if end_int < start_int:
            errors.append(f"{seq_id}: end must be greater than or equal to start.")
            continue
        if start_int < 1:
            errors.append(f"{seq_id}: start must be at least 1.")
            continue

        strand_value = row.get("Strand")
        strand = -1 if str(strand_value).strip() == "-" else 1
        source = "Manual" if is_blank(row.get("Source")) else str(row.get("Source")).strip()
        base_key = (str(key).strip(), start_int - 1, end_int, strand, source)
        join_text = "" if is_blank(row.get(JOIN_COLUMN)) else str(row.get(JOIN_COLUMN)).strip()
        # Features that differ only in their joined parts (e.g. two isoforms
        # with the same outer bounds) are distinct.  A row with a blank Join,
        # such as a qualifier row added by hand, still joins the first feature
        # with matching coordinates, as before.
        if join_text:
            group_key = base_key + (join_text,)
        else:
            group_key = next((g for g in order if g[:5] == base_key), base_key + ("",))

        feature = grouped.get(group_key)
        if feature is None:
            parts = decode_parts(row.get(JOIN_COLUMN))
            # Keep a join only while its outer bounds still match the row.
            if parts and (
                min(part_start for part_start, _ in parts) + 1 != start_int
                or max(part_end for _, part_end in parts) != end_int
            ):
                parts = []
            provenance = _provenance_from_cell(row.get(PROVENANCE_COLUMN))
            feature = Feature(
                key=str(key).strip(),
                start=start_int - 1,
                end=end_int,
                strand=strand,
                source=source,
                qualifiers={},
                parts=parts if len(parts) > 1 else [],
                provenance=provenance,
            )
            grouped[group_key] = feature
            order.append(group_key)

        qualifier = row.get("Qualifier")
        if not is_blank(qualifier):
            name = str(qualifier).strip()
            value = "" if is_blank(row.get("Value")) else str(row.get("Value")).strip()
            # Repeated rows with the same qualifier name are all kept.  An
            # identical repeat of a once-only qualifier (e.g. /gene) is a
            # harmless duplicate and is dropped; a differing one is kept so
            # validation can report it rather than silently losing a value.
            if not (name in SINGLE_VALUE_QUALIFIERS and value in qualifier_values(feature.qualifiers.get(name))):
                add_qualifier_value(feature.qualifiers, name, value)

    features = [grouped[group_key] for group_key in order]
    for feature in features:
        if feature.key == "pseudogene" and "pseudo" not in feature.qualifiers:
            feature.qualifiers["pseudo"] = "true"
    return features, errors
