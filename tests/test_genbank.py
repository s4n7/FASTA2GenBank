"""Tests for GenBank flat-file generation and Biopython validation."""

from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.features import Feature


def test_build_genbank_single_feature():
    features = [
        Feature(key="gene", start=0, end=10, strand=1, source="Manual")
    ]
    text = build_genbank_record(
        seq_id="TEST1",
        sequence="ACGTACGTAC",
        features=features,
        molecule_type="genomic DNA",
    )
    assert "LOCUS" in text
    assert "FEATURES" in text
    assert "ORIGIN" in text
    text_lines = text.splitlines()
    assert text_lines[-1] == "//"
    assert any("gene" in line and "1..10" in line for line in text_lines)


def test_build_genbank_minus_strand():
    features = [
        Feature(key="gene", start=0, end=10, strand=-1, source="Manual")
    ]
    text = build_genbank_record(
        seq_id="TEST1",
        sequence="ACGTACGTAC",
        features=features,
        molecule_type="genomic DNA",
    )
    assert "complement(1..10)" in text


def test_build_genbank_joined_feature():
    features = [
        Feature(
            key="CDS",
            start=0,
            end=30,
            strand=1,
            source="Manual",
            parts=[(0, 10), (20, 30)],
            qualifiers={"gene": "x"},
        )
    ]
    text = build_genbank_record(
        seq_id="TEST1",
        sequence="A" * 30,
        features=features,
        molecule_type="genomic DNA",
    )
    assert "join(1..10,21..30)" in text


def test_validate_genbank_record_passes():
    features = [
        Feature(key="gene", start=0, end=10, strand=1, source="Manual")
    ]
    text = build_genbank_record(
        seq_id="TEST1",
        sequence="ACGTACGTAC",
        features=features,
        molecule_type="genomic DNA",
    )
    valid, errors, length = validate_genbank_record(text)
    assert valid
    assert errors == []
    assert length == 10


def test_validate_genbank_record_catches_length_mismatch():
    # Build a record then corrupt the LOCUS length manually.
    features = [Feature(key="gene", start=0, end=10, strand=1, source="Manual")]
    text = build_genbank_record(
        seq_id="TEST1",
        sequence="ACGTACGTAC",
        features=features,
        molecule_type="genomic DNA",
    )
    corrupted = text.replace("10 bp", "999 bp")
    valid, errors, length = validate_genbank_record(corrupted)
    assert not valid
    assert any("LOCUS length" in e for e in errors)


def test_validate_genbank_rejects_out_of_bounds_feature():
    features = [Feature(key="gene", start=0, end=100, strand=1, source="Manual")]
    try:
        build_genbank_record(
            seq_id="TEST1",
            sequence="ACGT",
            features=features,
            molecule_type="genomic DNA",
        )
        assert False, "Expected ValueError for out-of-bounds feature"
    except ValueError:
        pass


def test_build_genbank_partial_location_uses_fuzzy_boundaries():
    feature = Feature(
        key="CDS", start=0, end=9, strand=1, source="Manual",
        qualifiers={"partial": "05", "codon_start": "1"},
    )
    text = build_genbank_record(
        seq_id="PARTIAL1", sequence="ATGAAATTT", features=[feature],
        molecule_type="other DNA",
    )
    assert "1..>9" in text
    valid, errors, length = validate_genbank_record(text)
    assert valid, errors
    assert length == 9


def test_genbank_export_keeps_provenance_out_of_biological_notes():
    from fasta2genbank.provenance import Provenance
    feature = Feature(
        key="gene", start=0, end=9, strand=1, source="Transferred",
        provenance=Provenance(
            reference_accession="NC_987654.1", database="ncbi_nucleotide",
            alignment_identity=0.98, alignment_coverage=0.91,
            orientation="reverse", evidence_level="partial", partial=True,
        ),
    )
    text = build_genbank_record("prov", "ACGTACGTA", [feature])
    assert "reference=NC_987654.1" not in text
    assert "identity=0.980" not in text
    assert "orientation=reverse" not in text
