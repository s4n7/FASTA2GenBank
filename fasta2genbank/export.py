"""Export feature tables in NCBI table2asn text format.

Output format (one block per sequence):

    >Feature <seqid>
    <start>\t<stop>\t<key>
    \t\t\t<qualifier>\t<value>
    ...

Coordinates are 1-based inclusive. Qualifier lines leave the first three
columns blank (three tabs), which is the standard table2asn five-column layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List

from .features import FEATURE_TYPES, Feature, first_qualifier, iter_qualifier_items


def _cell(value) -> str:
    """Keep a value on one tab-separated line."""
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


@dataclass
class FeatureTable:
    """A single sequence's feature table."""

    seq_id: str
    features: List[Feature] = field(default_factory=list)

    def text(self) -> str:
        """Render this table as a ``>Feature`` block."""
        lines = [f">Feature {_cell(self.seq_id)}"]
        for feature in self.features:
            intervals = feature.intervals()
            partial_flag = first_qualifier(feature.qualifiers, "partial", "00")
            partial_5 = len(partial_flag) == 2 and partial_flag[0] != "0"
            partial_3 = len(partial_flag) == 2 and partial_flag[1] != "0"
            for index, (start, end) in enumerate(intervals):
                first_part = index == 0
                last_part = index == len(intervals) - 1
                # NCBI feature-table partial markers follow transcriptional
                # orientation: '<' marks an unknown lower bound and '>' an
                # unknown upper bound.
                if feature.strand == -1:
                    out_start, out_stop = str(end), str(start + 1)
                    if first_part and partial_5:
                        out_start = ">" + out_start
                    if last_part and partial_3:
                        out_stop = "<" + out_stop
                else:
                    out_start, out_stop = str(start + 1), str(end)
                    if first_part and partial_5:
                        out_start = "<" + out_start
                    if last_part and partial_3:
                        out_stop = ">" + out_stop
                if index == 0:
                    lines.append(f"{out_start}\t{out_stop}\t{_cell(feature.key)}")
                else:
                    lines.append(f"{out_start}\t{out_stop}")
            # Provenance is review metadata; do not emit it as a biological
            # note in a submission feature table.
            # Repeated qualifiers (several db_xref, EC_number ...) each get a line.
            for name, value in iter_qualifier_items(feature.qualifiers):
                if name == "partial":
                    continue  # represented by fuzzy coordinates, not a qualifier
                lines.append(f"\t\t\t{_cell(name)}\t{_cell(value)}")
        return "\n".join(lines)


def build_table_text(seq_id: str, features: List[Feature]) -> str:
    """Build the text for a single sequence."""
    return FeatureTable(seq_id=seq_id, features=list(features)).text()


def build_text(sequences: Dict[str, List[Feature]]) -> str:
    """Build one text document containing a ``>Feature`` block per sequence."""
    blocks = [
        FeatureTable(seq_id=seq_id, features=features).text()
        for seq_id, features in sequences.items()
    ]
    if not blocks:
        return ""
    return "\n\n".join(blocks) + "\n"


def feature_types() -> List[str]:
    """Return the supported feature keys."""
    return list(FEATURE_TYPES)
