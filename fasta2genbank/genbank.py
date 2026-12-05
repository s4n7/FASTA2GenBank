"""Standards-compliant GenBank flat-file generation and independent validation.

Biopython's GenBank writer owns LOCUS/FEATURES/ORIGIN formatting. This avoids
hand-built fixed-column LOCUS records that parse with warnings or malformed
feature locations.
"""

from __future__ import annotations

import warnings
from datetime import datetime, timezone
from io import StringIO
from typing import List, Optional, Tuple

from Bio import BiopythonParserWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition, BeforePosition, CompoundLocation, FeatureLocation, SeqFeature,
)
from Bio.SeqRecord import SeqRecord

from .features import Feature, first_qualifier, qualifier_values


def _make_location(feature: Feature):
    intervals = feature.intervals()
    if not intervals:
        raise ValueError(f"Feature {feature.key} has no location intervals.")
    locations = []
    partial_flag = first_qualifier(feature.qualifiers, "partial", "00")
    partial_5 = len(partial_flag) == 2 and partial_flag[0] != "0"
    partial_3 = len(partial_flag) == 2 and partial_flag[1] != "0"
    for index, (start, end) in enumerate(intervals):
        if start < 0 or end <= start:
            raise ValueError(f"Feature {feature.key} has invalid interval {start}..{end}.")
        fuzzy_start, fuzzy_end = start, end
        first_part = index == 0
        last_part = index == len(intervals) - 1
        if feature.strand == 1:
            if first_part and partial_5:
                fuzzy_start = BeforePosition(start)
            if last_part and partial_3:
                fuzzy_end = AfterPosition(end)
        else:
            if first_part and partial_5:
                fuzzy_end = AfterPosition(end)
            if last_part and partial_3:
                fuzzy_start = BeforePosition(start)
        locations.append(FeatureLocation(fuzzy_start, fuzzy_end, strand=feature.strand))
    if len(locations) == 1:
        return locations[0]
    return CompoundLocation(locations, operator="join")


def build_genbank_record(
    seq_id: str,
    sequence: str,
    features: List[Feature],
    molecule_type: str = "genomic DNA",
    topology: str = "linear",
    division: str = "PLN",
    accession: Optional[str] = None,
    version: Optional[str] = None,
    definition: Optional[str] = None,
    date: Optional[str] = None,
) -> str:
    """Build one GenBank record, rejecting invalid coordinates/strand values."""
    if not sequence:
        raise ValueError("Cannot write an empty nucleotide sequence as GenBank.")
    seq_len = len(sequence)
    seq_features = []
    for feature in features:
        if feature.strand not in (1, -1):
            raise ValueError(f"Feature {feature.key} has invalid strand {feature.strand}.")
        for start, end in feature.intervals():
            if start < 0 or end > seq_len or end <= start:
                raise ValueError(
                    f"Feature {feature.key} at {start + 1}..{end} is outside "
                    f"sequence bounds (1..{seq_len}) or malformed."
                )
        intervals = feature.intervals()
        for (prev_start, prev_end), (start, end) in zip(intervals, intervals[1:]):
            # Parts are listed in transcription order: ascending on the plus
            # strand, descending on the minus strand, and never overlapping.
            if (feature.strand == 1 and start < prev_end) or (feature.strand == -1 and end > prev_start):
                raise ValueError(
                    f"Feature {feature.key} has joined parts that overlap or are not in "
                    f"{'ascending' if feature.strand == 1 else 'descending'} transcription order."
                )
        # Provenance is internal review metadata, not a biological GenBank
        # qualifier. Keep it in the editor/audit data, never inject it into note.
        # Repeated qualifier values are all written, one /name="value" each.
        qualifiers = {}
        for key, raw in feature.qualifiers.items():
            if key == "partial":
                continue
            values = [value for value in qualifier_values(raw) if value != ""]
            if values:
                qualifiers[str(key)] = values
        seq_features.append(
            SeqFeature(_make_location(feature), type=feature.key, qualifiers=qualifiers)
        )

    record_id = version or accession or seq_id
    record = SeqRecord(
        Seq(sequence.upper()),
        id=record_id,
        name=(seq_id or "sequence")[:16],
        description=definition or f"{seq_id} nucleotide sequence.",
        features=seq_features,
    )
    mol = (molecule_type or "other").strip()
    # Biopython's LOCUS writer expects the short INSDC molecule token; retain
    # the more descriptive mol_type in the source feature qualifier separately.
    if "RNA" in mol.upper():
        locus_molecule = "RNA"
    elif "DNA" in mol.upper() or mol.lower() == "cdna":
        locus_molecule = "DNA"
    else:
        locus_molecule = "DNA"
    record.annotations["molecule_type"] = locus_molecule
    record.annotations["topology"] = topology if topology in {"linear", "circular"} else "linear"
    record.annotations["data_file_division"] = division[:3].upper()
    record.annotations["date"] = date or datetime.now(timezone.utc).strftime("%d-%b-%Y").upper()
    record.annotations["accessions"] = [accession or seq_id]
    record.annotations["keywords"] = ["."]

    output = StringIO()
    SeqIO.write(record, output, "genbank")
    return output.getvalue()


def validate_genbank_record(text: str) -> Tuple[bool, List[str], Optional[int]]:
    """Re-parse output independently and check LOCUS/ORIGIN/features consistency."""
    errors: List[str] = []
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", BiopythonParserWarning)
            records = list(SeqIO.parse(StringIO(text), "genbank"))
        for warning in caught:
            errors.append(f"GenBank parser warning: {warning.message}")
    except Exception as exc:
        return False, [f"Biopython could not parse GenBank output: {exc}"], None

    if not records:
        return False, errors + ["No GenBank records found in output."], None

    first_length = len(records[0].seq)
    for record in records:
        seq_len = len(record.seq)
        if not seq_len:
            errors.append(f"Record {record.id} has an empty sequence.")
        # Validate every parsed feature and every part, not only outer bounds.
        for feat in record.features:
            loc = feat.location
            if loc is None:
                errors.append(f"Feature {feat.type} has no parseable location.")
                continue
            if loc.strand not in (1, -1, None):
                errors.append(f"Feature {feat.type} has invalid strand {loc.strand}.")
            for part in getattr(loc, "parts", [loc]):
                start, end = int(part.start), int(part.end)
                if start < 0 or end > seq_len or end <= start:
                    errors.append(
                        f"Feature {feat.type} interval {start + 1}..{end} "
                        f"outside sequence bounds (1..{seq_len})."
                    )
        # Biopython parses LOCUS length into annotations/sequence length; also
        # inspect the raw LOCUS line to detect an advertised-length mismatch.
        locus = next((line for line in text.splitlines() if line.startswith("LOCUS")), "")
        fields = locus.split()
        if fields and fields[0] == "LOCUS" and len(fields) > 2:
            try:
                declared = int(fields[2])
                if declared != seq_len:
                    errors.append(
                        f"LOCUS length ({declared}) does not match ORIGIN sequence length ({seq_len})."
                    )
            except ValueError:
                errors.append("LOCUS line does not contain a valid sequence length.")
    return (len(errors) == 0), errors, first_length
