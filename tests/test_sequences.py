"""Tests for sequence parsing, reference parsing, and alignment."""

import random

import pytest

from fasta2genbank.sequences import (
    align_by_seeds,
    parse_fasta,
    parse_reference_record,
    sequence_from_text,
    safe_filename,
)


def _genbank(features: str, sequence: str) -> str:
    return (
        f"LOCUS       TEST_REF{' ' * 17}{len(sequence)} bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  test reference.\n"
        "ACCESSION   TEST_REF\n"
        "VERSION     TEST_REF.1\n"
        "FEATURES             Location/Qualifiers\n"
        f"{features}"
        "ORIGIN\n"
        f"        1 {sequence}\n"
        "//\n"
    )


def test_sequence_from_text_valid():
    seq = sequence_from_text("acgtACGT", identifier="sample")
    assert seq.identifier == "sample"
    assert str(seq.seq) == "ACGTACGT"
    assert seq.length == 8


def test_sequence_from_text_invalid_chars():
    with pytest.raises(ValueError, match="Invalid DNA characters"):
        sequence_from_text("ACGTXYZ")


def test_sequence_from_text_empty():
    with pytest.raises(ValueError, match="at least one nucleotide"):
        sequence_from_text("")


def test_parse_fasta_single_raw():
    seqs = parse_fasta("ATGGCC", default_identifier="rawseq")
    assert len(seqs) == 1
    assert seqs[0].identifier == "rawseq"


def test_parse_fasta_multi():
    text = ">geneA\nATGC\n>geneB\nCGTA\n"
    seqs = parse_fasta(text)
    assert len(seqs) == 2
    assert seqs[0].identifier == "geneA"
    assert seqs[1].identifier == "geneB"


def test_parse_fasta_empty():
    with pytest.raises(ValueError):
        parse_fasta("")


def test_parse_fasta_duplicate_identifier():
    text = ">dup\nATGC\n>dup\nCGTA\n"
    with pytest.raises(ValueError, match="Duplicate"):
        parse_fasta(text)


def test_safe_filename():
    assert safe_filename("My Gene v1") == "My_Gene_v1"
    assert safe_filename("") == "sequence"


def test_parse_reference_record_keeps_source_and_parts():
    sequence = "ACGT" * 50
    features = (
        "     source          1..200\n"
        '                     /organism="Escherichia coli"\n'
        "     CDS             join(1..30,81..120)\n"
        '                     /gene="lacZ"\n'
        "     regulatory      1..50\n"
        '                     /regulatory_class="promoter"\n'
    )
    reference, parsed = parse_reference_record(_genbank(features, sequence))
    assert reference is not None
    assert len(reference) == 200
    assert [feature["key"] for feature in parsed] == ["source", "CDS", "regulatory"]
    cds = parsed[1]
    assert cds["parts"] == [(0, 30), (80, 120)]
    assert cds["start"] == 0
    assert cds["end"] == 120
    assert parsed[2]["qualifiers"]["regulatory_class"] == ["promoter"]


def test_parse_reference_record_minus_strand_parts_are_descending():
    sequence = "ACGT" * 50
    features = (
        "     mRNA            complement(join(1..30,81..120))\n"
        '                     /product="test transcript"\n'
    )
    _, parsed = parse_reference_record(_genbank(features, sequence))
    transcript = parsed[0]
    assert transcript["strand"] == -1
    assert transcript["parts"] == [(80, 120), (0, 30)]


def _random_sequence(length: int, seed: int = 7) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_align_by_seeds_finds_subregion():
    reference = _random_sequence(400)
    query = reference[100:260]
    blocks = align_by_seeds(query, reference)
    assert blocks == [(0, 160, 100, 260)]


def test_align_by_seeds_treats_u_as_t():
    reference = _random_sequence(400)
    query = reference[100:260].replace("T", "U")
    assert align_by_seeds(query, reference) == [(0, 160, 100, 260)]


def test_align_by_seeds_handles_deletion():
    reference = _random_sequence(400)
    query = reference[:120] + reference[150:]
    blocks = align_by_seeds(query, reference)
    assert len(blocks) == 2
    assert blocks[0][0] == 0
    assert blocks[0][2] == 0
    assert 118 <= blocks[0][1] <= 122
    assert blocks[1][0] <= 122
    assert blocks[1][2] >= 148


def test_align_naive_retains_terminal_context_when_semiglobal_path_is_supported():
    from fasta2genbank.sequences import align_naive

    reference = "ACGTTGCAACGATCGTACCTGACTGATCGTAGCTAGCATCGATCG"
    # Two terminal substitutions are retained by the anchored semiglobal pass.
    query = "TT" + reference
    blocks = align_naive(query, reference)
    assert blocks
    assert sum(q1 - q0 for q0, q1, _, _ in blocks) >= len(reference)
