"""Tests for the editable feature table conversion."""

import pandas as pd

from fasta2genbank.editor import (
    EDITOR_COLUMNS,
    decode_parts,
    encode_parts,
    features_to_rows,
    rows_to_features,
)
from fasta2genbank.features import Feature


def _frame(features):
    return pd.DataFrame(features_to_rows(features), columns=EDITOR_COLUMNS)


def test_join_encoding_round_trip():
    parts = [(0, 10), (20, 30)]
    assert encode_parts(parts) == "1-10;21-30"
    assert decode_parts("1-10;21-30") == parts


def test_decode_parts_rejects_malformed_values():
    assert decode_parts("") == []
    assert decode_parts("10") == []
    assert decode_parts("0-10") == []
    assert decode_parts("20-10") == []
    assert decode_parts("a-b") == []


def test_editor_round_trip_preserves_every_qualifier():
    feature = Feature(
        key="CDS",
        start=9,
        end=70,
        strand=-1,
        source="Transferred",
        qualifiers={
            "gene": "lacZ",
            "product": "beta-galactosidase",
            "protein_id": "ABC12345.1",
            "codon_start": "1",
            "transl_table": "11",
        },
        parts=[(9, 30), (50, 70)],
    )

    rows = features_to_rows([feature])
    assert len(rows) == 5
    rebuilt, errors = rows_to_features(_frame([feature]), "TEST_REF.1")

    assert errors == []
    assert len(rebuilt) == 1
    assert rebuilt[0].key == "CDS"
    assert rebuilt[0].start == 9
    assert rebuilt[0].end == 70
    assert rebuilt[0].strand == -1
    assert rebuilt[0].source == "Transferred"
    assert rebuilt[0].qualifiers == feature.qualifiers
    assert rebuilt[0].parts == [(9, 30), (50, 70)]


def test_editor_keeps_feature_without_qualifiers():
    feature = Feature(key="exon", start=0, end=10, source="Manual")
    rebuilt, errors = rows_to_features(_frame([feature]), "SEQ1")

    assert errors == []
    assert len(rebuilt) == 1
    assert rebuilt[0].qualifiers == {}


def test_editor_drops_join_when_outer_coordinates_change():
    feature = Feature(
        key="CDS",
        start=0,
        end=30,
        source="Manual",
        parts=[(0, 10), (20, 30)],
    )
    frame = _frame([feature])
    frame.loc[0, "End"] = 40

    rebuilt, errors = rows_to_features(frame, "SEQ1")
    assert errors == []
    assert rebuilt[0].parts == []


def test_editor_reports_invalid_coordinates():
    frame = pd.DataFrame(
        [
            {
                "Key": "gene",
                "Start (1-based)": 20,
                "End": 10,
                "Strand": "+",
                "Source": "Manual",
                "Join": "",
                "Qualifier": "",
                "Value": "",
            }
        ],
        columns=EDITOR_COLUMNS,
    )
    rebuilt, errors = rows_to_features(frame, "SEQ1")

    assert rebuilt == []
    assert any("end must be" in error for error in errors)


def test_editor_rejects_fractional_coordinates():
    frame = pd.DataFrame(
        [
            {
                "Key": "gene",
                "Start (1-based)": 1.5,
                "End": 10,
                "Strand": "+",
                "Source": "Manual",
                "Join": "",
                "Qualifier": "",
                "Value": "",
            }
        ],
        columns=EDITOR_COLUMNS,
    )
    rebuilt, errors = rows_to_features(frame, "SEQ1")

    assert rebuilt == []
    assert any("whole numbers" in error for error in errors)


def test_editor_adds_pseudo_qualifier_to_pseudogene():
    feature = Feature(key="pseudogene", start=0, end=10, source="Manual")
    rebuilt, errors = rows_to_features(_frame([feature]), "SEQ1")

    assert errors == []
    assert rebuilt[0].qualifiers == {"pseudo": "true"}


def test_editor_round_trip_preserves_provenance_evidence():
    from fasta2genbank.provenance import Provenance
    feature = Feature(
        key="CDS", start=2, end=20, strand=-1, source="Transferred",
        qualifiers={"gene": "x"},
        provenance=Provenance(
            reference_accession="NC_000001.11", database="ncbi_nucleotide",
            alignment_identity=0.99, alignment_coverage=0.95,
            orientation="reverse", evidence_level="verified", partial=False,
        ),
    )
    frame = pd.DataFrame(features_to_rows([feature]), columns=EDITOR_COLUMNS)
    rebuilt, errors = rows_to_features(frame, "seq")
    assert not errors
    evidence = rebuilt[0].provenance
    assert evidence.reference_accession == "NC_000001.11"
    assert evidence.database == "ncbi_nucleotide"
    assert evidence.alignment_identity == 0.99
    assert evidence.alignment_coverage == 0.95
    assert evidence.orientation == "reverse"
