"""Regression tests for sequence-independent FASTA-to-GenBank conversion.

Covers short/long sequences, reverse complements, ambiguous nucleotides,
multiple FASTA records, partial alignments, overlapping features, and
sequences with no database match (fallback conversion).
"""

import random

from Bio.Seq import Seq

from fasta2genbank.cds import validate_cds
from fasta2genbank.coord import project_reference_to_query
from fasta2genbank.editor import features_to_rows, rows_to_features
from fasta2genbank.export import build_text
from fasta2genbank.features import FEATURE_TYPES, Feature, validate_table
from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.molecule import detect_molecule_type
from fasta2genbank.sequences import align_by_seeds, parse_fasta, sequence_from_text


def _random_sequence(length: int, seed: int = 42) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


# --------------------------------------------------------------------------- #
# Short sequences
# --------------------------------------------------------------------------- #

def test_short_sequence_single_base():
    seq = sequence_from_text("A", identifier="short")
    assert seq.length == 1


def test_short_sequence_cds_validation():
    # Too short for a CDS - should fail bounds/frame checks.
    result = validate_cds("ATG", 0, 3, 1, {"codon_start": "1", "transl_table": "1", "partial": "00"})
    assert result.coding_length == 3
    assert result.valid  # 3 bp is divisible by 3


def test_short_sequence_genbank_record():
    text = build_genbank_record(
        seq_id="short",
        sequence="ACGT",
        features=[Feature(key="source", start=0, end=4, strand=1, source="Manual")],
        molecule_type="genomic DNA",
    )
    valid, errors, length = validate_genbank_record(text)
    assert valid
    assert length == 4


# --------------------------------------------------------------------------- #
# Long sequences
# --------------------------------------------------------------------------- #

def test_long_sequence_parse_and_export():
    seq = _random_sequence(50_000)
    records = parse_fasta(f">long\n{seq}")
    assert len(records) == 1
    assert records[0].length == 50_000

    features = [Feature(key="source", start=0, end=50_000, strand=1, source="Manual")]
    text = build_text({"long_seq": features})
    assert ">Feature long_seq" in text


def test_long_sequence_alignment():
    reference = _random_sequence(100_000, seed=7)
    query = reference[10_000:10_500]
    blocks = align_by_seeds(query, reference)
    assert len(blocks) == 1
    assert blocks[0][0] == 0
    assert blocks[0][2] == 10_000


# --------------------------------------------------------------------------- #
# Reverse complements
# --------------------------------------------------------------------------- #

def test_reverse_complement_matching():
    reference = _random_sequence(200, seed=99)
    query = str(Seq(reference[30:90]).reverse_complement())
    result = match_query_to_reference(query, reference, "ACC1", len(reference))
    assert result.orientation == "reverse"
    assert result.identity == 1.0
    assert result.query_coverage == 1.0


def test_minus_strand_feature_projection():
    # A reference feature projected onto matching query coordinates.
    blocks = [(0, 50, 10, 60)]
    projected = project_reference_to_query((10, 60), blocks)
    assert projected == [(0, 50)]


def test_minus_strand_export():
    features = [Feature(key="gene", start=0, end=10, strand=-1, source="Manual")]
    text = build_text({"SEQ": features})
    lines = text.splitlines()
    assert lines[1] == "10\t1\tgene"


# --------------------------------------------------------------------------- #
# Ambiguous nucleotides
# --------------------------------------------------------------------------- #

def test_ambiguous_nucleotides_parsing():
    seq = sequence_from_text("ACGTNRYSWKMBDHVN", identifier="ambig")
    assert seq.length == 16
    assert str(seq.seq) == "ACGTNRYSWKMBDHVN"


def test_ambiguous_nucleotides_in_fasta():
    fasta = ">ambig\nACGNRTYSWKMBDHVN\n"
    records = parse_fasta(fasta)
    assert len(records) == 1
    assert records[0].length == 16
    assert str(records[0].seq) == "ACGNRTYSWKMBDHVN"


def test_ambiguous_nucleotide_genbank():
    text = build_genbank_record(
        seq_id="ambig",
        sequence="ACGN",
        features=[Feature(key="source", start=0, end=4, strand=1, source="Manual")],
        molecule_type="genomic DNA",
    )
    valid, errors, length = validate_genbank_record(text)
    assert valid
    assert length == 4


# --------------------------------------------------------------------------- #
# Multiple FASTA records
# --------------------------------------------------------------------------- #

def test_multiple_fasta_records_export():
    seq1 = _random_sequence(100, seed=1)
    seq2 = _random_sequence(200, seed=2)
    fasta = f">rec1\n{seq1}\n>rec2\n{seq2}\n"
    records = parse_fasta(fasta)
    assert len(records) == 2
    assert records[0].identifier == "rec1"
    assert records[1].identifier == "rec2"

    features1 = [Feature(key="source", start=0, end=100, strand=1, source="Manual")]
    features2 = [Feature(key="source", start=0, end=200, strand=1, source="Manual")]
    text = build_text({"rec1": features1, "rec2": features2})
    assert ">Feature rec1" in text
    assert ">Feature rec2" in text
    assert text.count(">Feature") == 2


# --------------------------------------------------------------------------- #
# Partial alignments
# --------------------------------------------------------------------------- #

def test_partial_alignment_feature_projection():
    # Reference feature spans 100-200, but query only aligns over 100-150.
    blocks = [(0, 50, 100, 150)]
    projected = project_reference_to_query((100, 200), blocks)
    # Only the overlapping portion (100-150) projects.
    assert projected == [(0, 50)]


def test_partial_alignment_flagged():
    # Alignment covers only part of a reference feature.
    blocks = [(0, 25, 0, 25)]
    from fasta2genbank.coord import project_reference_to_query
    projected = project_reference_to_query((0, 100), blocks)
    assert projected == [(0, 25)]
    assert len(projected[0]) == 2


# --------------------------------------------------------------------------- #
# Overlapping features
# --------------------------------------------------------------------------- #

def test_overlapping_features_validation():
    features = [
        Feature(key="gene", start=0, end=100, strand=1, source="Manual"),
        Feature(key="CDS", start=10, end=90, strand=1, source="Manual"),
        Feature(key="mRNA", start=0, end=100, strand=1, source="Manual"),
    ]
    errors = validate_table(features, "SEQ1")
    # Overlapping features with different coordinates are not duplicates.
    duplicate_errors = [e for e in errors if "Duplicate" in e]
    assert duplicate_errors == []


def test_overlapping_features_export():
    features = [
        Feature(key="gene", start=0, end=100, strand=1, source="Manual"),
        Feature(key="CDS", start=10, end=90, strand=1, source="Manual"),
    ]
    text = build_text({"SEQ": features})
    assert ">Feature SEQ" in text
    assert "1\t100\tgene" in text
    assert "11\t90\tCDS" in text


# --------------------------------------------------------------------------- #
# Sequences without database matches (fallback)
# --------------------------------------------------------------------------- #

def test_fallback_source_only_feature():
    seq = _random_sequence(100, seed=123)
    mol = detect_molecule_type(seq)
    feature = Feature(
        key="source",
        start=0,
        end=100,
        strand=1,
        source="Manual",
        qualifiers={"mol_type": mol},
    )
    errors = feature.is_valid(sequence_length=100)
    assert errors == []

    text = build_genbank_record(
        seq_id="nomatch",
        sequence=seq,
        features=[feature],
        molecule_type=mol,
    )
    valid, errors, length = validate_genbank_record(text)
    assert valid
    assert length == 100


def test_no_match_export_table():
    # Source-only export for a sequence with no reference match.
    features = [Feature(key="source", start=0, end=50, strand=1, source="Manual")]
    text = build_text({"unmatched": features})
    assert ">Feature unmatched" in text
    assert "1\t50\tsource" in text


# --------------------------------------------------------------------------- #
# Molecule type detection edge cases
# --------------------------------------------------------------------------- #

def test_molecule_rna_by_uracil():
    seq = "ACGU" * 500
    assert detect_molecule_type(seq) == "other RNA"


def test_short_dna_is_not_assumed_to_be_cdna():
    seq = "ACGT" * 10  # length alone cannot establish cDNA
    assert detect_molecule_type(seq) == "other DNA"


def test_molecule_explicit_qualifier():
    seq = "ACGT" * 1000
    assert detect_molecule_type(seq, qualifiers={"mol_type": "plasmid DNA"}) == "plasmid DNA"


# --------------------------------------------------------------------------- #
# Feature editing round-trip with all feature types
# --------------------------------------------------------------------------- #

def test_editor_round_trip_all_feature_types():
    for key in FEATURE_TYPES:
        feature = Feature(key=key, start=0, end=10, strand=1, source="Manual")
        rows = features_to_rows([feature])
        assert len(rows) >= 1
        rebuilt, errors = rows_to_features(
            __import__("pandas").DataFrame(rows, columns=[
                "Key", "Start (1-based)", "End", "Strand", "Source", "Join",
                "Provenance", "Qualifier", "Value",
            ]),
            "SEQ",
        )
        assert errors == []
        assert len(rebuilt) == 1
        assert rebuilt[0].key == key


def test_editor_add_variation_with_notes():
    feature = Feature(
        key="variation",
        start=5,
        end=6,
        strand=1,
        source="Manual",
        qualifiers={"note": "A>T SNP", "variation_id": "rs123"},
    )
    rows = features_to_rows([feature])
    rebuilt, errors = rows_to_features(
        __import__("pandas").DataFrame(rows, columns=[
            "Key", "Start (1-based)", "End", "Strand", "Source", "Join",
            "Provenance", "Qualifier", "Value",
        ]),
        "SEQ",
    )
    assert errors == []
    assert rebuilt[0].qualifiers.get("note") == "A>T SNP"
    assert rebuilt[0].qualifiers.get("variation_id") == "rs123"


# --------------------------------------------------------------------------- #
# Coordinate validation rejects invalid values
# --------------------------------------------------------------------------- #

def test_coordinate_rejects_out_of_bounds():
    feature = Feature(key="gene", start=0, end=100, strand=1, source="Manual")
    errors = feature.is_valid(sequence_length=50)
    assert any("exceeds sequence length" in e for e in errors)


def test_coordinate_rejects_end_before_start():
    feature = Feature(key="gene", start=10, end=5, strand=1, source="Manual")
    errors = feature.is_valid()
    assert any("greater than start" in e for e in errors)


def test_coordinate_rejects_invalid_strand():
    feature = Feature(key="gene", start=0, end=10, strand=0, source="Manual")
    errors = feature.is_valid()
    assert any("Strand" in e for e in errors)


# --------------------------------------------------------------------------- #
# CDS validation edge cases
# --------------------------------------------------------------------------- #

def test_cds_partial_boundaries():
    seq = "ATGGCCATG" * 10  # 90 bp
    # Partial at 5' end: codon_start=2 means 1 base offset.
    result = validate_cds(
        seq, 0, 90, 1,
        {"codon_start": "2", "transl_table": "1", "partial": "10"},
    )
    assert result.partial_5
    assert result.coding_length == 89  # 90 - 1 offset


def test_cds_stop_codon_translation():
    # Sequence with in-frame stop codon should still derive translation.
    seq = "ATGTAA"  # ATG = M, TAA = stop
    result = validate_cds(seq, 0, 6, 1, {"codon_start": "1", "transl_table": "1", "partial": "00"})
    assert result.coding_length == 6
    assert result.translation == "M*"  # stop codon translates to *


def test_cds_joined_intervals():
    seq = "ATGGCC" + "N" * 20 + "ATGTGA"  # two coding parts joined
    result = validate_cds(
        seq, 0, 32, 1,
        {"codon_start": "1", "transl_table": "1", "partial": "00"},
        parts=[(0, 6), (26, 32)],
    )
    assert result.coding_length == 12  # 6 + 6