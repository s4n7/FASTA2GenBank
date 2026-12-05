"""Tests for the table2asn text export."""

from fasta2genbank.export import FeatureTable, build_table_text, build_text
from fasta2genbank.features import Feature


def test_single_feature_block_header_and_coordinates():
    features = [Feature(key="gene", start=0, end=10, strand=1, source="Manual")]
    text = build_table_text("SEQ1", features)
    lines = text.splitlines()
    assert lines[0] == ">Feature SEQ1"
    assert lines[1] == "1\t10\tgene"


def test_qualifiers_are_grouped_and_indented():
    features = [
        Feature(
            key="CDS",
            start=0,
            end=30,
            strand=1,
            source="Transferred",
            qualifiers={"product": "p53", "gene": "TP53"},
        )
    ]
    text = build_table_text("SEQ1", features)
    lines = text.splitlines()
    # feature line, then sorted qualifier lines (gene before product)
    assert lines[1] == "1\t30\tCDS"
    assert lines[2] == "\t\t\tgene\tTP53"
    assert lines[3] == "\t\t\tproduct\tp53"


def test_feature_without_qualifiers_has_only_feature_line():
    features = [Feature(key="exon", start=4, end=9, strand=1, source="Manual")]
    text = build_table_text("SEQ1", features)
    assert text.splitlines()[1] == "5\t9\texon"


def test_pseudogene_qualifier():
    features = [
        Feature(
            key="pseudogene",
            start=0,
            end=20,
            strand=1,
            source="Manual",
            qualifiers={"pseudo": "true", "gene": "foo"},
        )
    ]
    text = build_table_text("SEQ1", features)
    assert "\t\t\tgene\tfoo" in text
    assert "\t\t\tpseudo\ttrue" in text


def test_build_text_multiple_sequences():
    sequences = {
        "geneA": [Feature(key="gene", start=0, end=50, strand=1, source="Transferred")],
        "geneB": [Feature(key="mRNA", start=0, end=80, strand=-1, source="Manual")],
    }
    text = build_text(sequences)
    assert ">Feature geneA" in text
    assert ">Feature geneB" in text
    # blocks separated by a blank line
    assert "\n\n>Feature geneB" in text


def test_build_text_empty():
    assert build_text({}) == ""


def test_feature_table_text_matches_build_table_text():
    features = [Feature(key="gene", start=0, end=5, strand=1, source="Manual")]
    table = FeatureTable(seq_id="X", features=features)
    assert table.text() == build_table_text("X", features)


def test_minus_strand_coordinates_are_reversed():
    features = [Feature(key="gene", start=0, end=10, strand=-1, source="Manual")]
    lines = build_table_text("SEQ1", features).splitlines()
    assert lines[1] == "10\t1\tgene"


def test_joined_feature_emits_continuation_lines():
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
    lines = build_table_text("SEQ1", features).splitlines()
    assert lines[1] == "1\t10\tCDS"
    assert lines[2] == "21\t30"
    assert lines[3] == "\t\t\tgene\tx"


def test_minus_strand_joined_feature_uses_transcription_order():
    features = [
        Feature(
            key="tRNA",
            start=4534,
            end=4626,
            strand=-1,
            source="Manual",
            parts=[(4589, 4626), (4534, 4570)],
        )
    ]
    lines = build_table_text("SEQ1", features).splitlines()
    assert lines[1] == "4626\t4590\ttRNA"
    assert lines[2] == "4570\t4535"


def test_partial_cds_boundaries_use_feature_table_fuzzy_coordinates():
    feature = Feature(
        key="CDS", start=0, end=9, strand=1, source="Manual",
        qualifiers={"partial": "05", "codon_start": "1"},
    )
    text = build_table_text("partial", [feature])
    assert "1\t>9\tCDS" in text
    assert "\tpartial\t" not in text


def test_minus_strand_partial_5prime_boundary_uses_greater_than():
    feature = Feature(
        key="CDS", start=0, end=9, strand=-1, source="Manual",
        qualifiers={"partial": "50"},
    )
    text = build_table_text("partial_minus", [feature])
    assert ">9\t1\tCDS" in text


def test_feature_table_keeps_provenance_out_of_submission_qualifiers():
    from fasta2genbank.provenance import Provenance
    feature = Feature(
        key="gene", start=0, end=12, strand=1, source="Transferred",
        provenance=Provenance(
            reference_accession="NC_123456.1", database="ncbi_nucleotide",
            alignment_identity=0.99, alignment_coverage=0.95,
            orientation="forward", evidence_level="verified",
        ),
    )
    text = build_table_text("prov", [feature])
    assert "reference=NC_123456.1" not in text
    assert "identity=0.990" not in text


def test_gene_feature_exports_as_single_spanning_interval():
    from fasta2genbank.export import build_table_text
    from fasta2genbank.features import Feature

    gene = Feature(
        key="gene", start=19, end=533, strand=1, source="Transferred",
        qualifiers={"gene": "HBB"},
        # Gene features must be a single spanning interval; joined parts are
        # appropriate for spliced CDS/exon/mRNA features, not gene.
        parts=[],
    )
    table = build_table_text("PZ780857", [gene])
    assert "20\t533\tgene" in table
    assert "20\t159\tgene" not in table
    assert "290\t533\n" not in table
