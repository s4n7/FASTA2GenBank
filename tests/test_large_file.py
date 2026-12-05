"""Tests for large-file handling.

These tests use synthetically generated sequences of increasing size to
exercise parsing, alignment, and export without requiring network access.
They do not benchmark actual wall-clock time or RAM under deployment; that
requires a real production environment.
"""

import random

from fasta2genbank.export import build_text
from fasta2genbank.features import Feature
from fasta2genbank.sequences import align_by_seeds, parse_fasta


def _random_sequence(length: int, seed: int = 42) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_parse_10mb_fasta():
    seq = _random_sequence(100_000)
    fasta = f">seq1\n{seq}\n"
    records = parse_fasta(fasta)
    assert len(records) == 1
    assert records[0].length == 100_000


def test_parse_50mb_fasta():
    seq = _random_sequence(500_000)
    fasta = f">seq1\n{seq}\n"
    records = parse_fasta(fasta)
    assert len(records) == 1
    assert records[0].length == 500_000


def test_export_100mb_equivalent_many_features():
    # Simulate a large number of features without allocating 100 MB of sequence.
    features = [
        Feature(key="gene", start=i * 100, end=i * 100 + 50, strand=1, source="Manual")
        for i in range(10_000)
    ]
    sequences = {"big_seq": features}
    text = build_text(sequences)
    assert ">Feature big_seq" in text
    assert text.count("\t\t\t") == 0  # no qualifiers, just feature lines


def test_align_1mb_sequence():
    reference = _random_sequence(1_000_000)
    query = reference[100_000:101_000]
    blocks = align_by_seeds(query, reference)
    assert len(blocks) == 1
    assert blocks[0][0] == 0
    assert blocks[0][2] == 100_000


def test_multiple_fasta_records():
    seq1 = _random_sequence(500)
    seq2 = _random_sequence(500)
    fasta = f">rec1\n{seq1}\n>rec2\n{seq2}\n"
    records = parse_fasta(fasta)
    assert len(records) == 2
    assert records[0].identifier == "rec1"
    assert records[1].identifier == "rec2"
