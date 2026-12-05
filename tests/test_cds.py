"""Tests for CDS validation."""

from fasta2genbank.cds import VALID_TRANSLATION_TABLES, validate_cds


def _make_qualifiers(**overrides):
    q = {"codon_start": "1", "transl_table": "11", "partial": "00"}
    q.update(overrides)
    return q


def test_valid_cds():
    seq = "ATGGCCATG" * 10  # 90 bp, divisible by 3, codon_start=1 means no offset
    result = validate_cds(seq, 0, 90, 1, _make_qualifiers())
    assert result.valid
    assert result.coding_length == 90  # codon_start=1: no offset
    assert result.translation_length == 30


def test_cds_not_divisible_by_3():
    seq = "ATGGCCATG" * 10 + "AT"  # 92 bp
    result = validate_cds(seq, 0, 92, 1, _make_qualifiers())
    assert not result.valid
    assert any("divisible by 3" in e for e in result.errors)


def test_cds_partial_flag_accepted():
    seq = "ATGGCCATG" * 10 + "AT"  # 92 bp, not div by 3
    result = validate_cds(seq, 0, 92, 1, _make_qualifiers(partial="05"))
    # "05": 5' complete (0), 3' partial (non-zero).
    assert not result.partial_5
    assert result.partial_3
    # With partial flag, non-divisible-by-3 is a warning, not an error.
    assert result.valid
    assert any("divisible by 3" in w for w in result.warnings)


def test_invalid_codon_start():
    seq = "ATGGCCATG" * 10
    result = validate_cds(seq, 0, 90, 1, _make_qualifiers(codon_start="4"))
    assert not result.valid
    assert any("codon_start" in e for e in result.errors)


def test_invalid_transl_table():
    seq = "ATGGCCATG" * 10
    result = validate_cds(seq, 0, 90, 1, _make_qualifiers(transl_table="99"))
    assert not result.valid
    assert any("transl_table" in e for e in result.errors)


def test_out_of_bounds_cds():
    seq = "ATG" * 10
    result = validate_cds(seq, 0, 100, 1, _make_qualifiers())
    assert not result.valid
    assert any("bounds" in e for e in result.errors)


def test_minus_strand_cds():
    seq = "CATGGCAT" * 10  # 80 bp, reverse-complementable
    result = validate_cds(seq, 0, 80, -1, _make_qualifiers())
    assert result.coding_length == 80
    assert result.translation_length == 26


def test_translation_mismatch_warning():
    seq = "ATGGCCATG" * 10
    result = validate_cds(seq, 0, 90, 1, _make_qualifiers(translation="MMMM"))
    assert any("translation" in w.lower() for w in result.warnings)


def test_translation_tables_cover_ncbi_range():
    assert "1" in VALID_TRANSLATION_TABLES
    assert "11" in VALID_TRANSLATION_TABLES
    assert "33" in VALID_TRANSLATION_TABLES
    assert "0" not in VALID_TRANSLATION_TABLES
    assert "7" not in VALID_TRANSLATION_TABLES  # unassigned genetic-code ID
    assert "34" not in VALID_TRANSLATION_TABLES


def test_minus_strand_joined_cds_preserves_transcription_order():
    # Genomic high interval is exon 1 in transcription order for a minus CDS.
    from Bio.Seq import Seq

    exon1 = "ATG"  # reverse complement in transcript is CAT
    exon2 = "AAA"  # reverse complement in transcript is TTT
    sequence = "".join([exon2, "CCC", exon1])
    result = validate_cds(
        sequence, 0, len(sequence), -1,
        {"codon_start": "1", "transl_table": "1", "partial": "00"},
        parts=[(6, 9), (0, 3)],
    )
    expected = str(Seq(exon1).reverse_complement() + Seq(exon2).reverse_complement())
    assert result.translation == str(Seq(expected).translate(table=1, cds=False))
