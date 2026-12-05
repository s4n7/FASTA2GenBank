"""Tests for reference sequence matching with quality evaluation."""

from fasta2genbank.matching import MatchResult, best_match, match_query_to_reference, rank_matches


def test_match_forward_orientation():
    reference = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"  # 40 bp
    query = reference[10:30]  # exact 20 bp sub-region
    result = match_query_to_reference(query, reference, "ACC1", len(reference))
    assert result.orientation == "forward"
    assert result.identity == 1.0
    assert result.query_coverage == 1.0


def test_match_reverse_orientation():
    from Bio.Seq import Seq

    # Non-repetitive, non-self-complementary sequence.
    reference = "GATCCAGTACGTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA"  # 49 bp
    query = str(Seq(reference[10:30]).reverse_complement())
    result = match_query_to_reference(query, reference, "ACC1", len(reference))
    assert result.orientation == "reverse"
    assert result.identity == 1.0


def test_match_low_quality_for_unrelated():
    reference = "ACGT" * 50
    query = "GGGG" * 50  # no shared k-mers
    result = match_query_to_reference(query, reference, "ACC1", len(reference))
    assert result.quality_score < 0.5


def test_best_match_filters_low_quality():
    good = MatchResult(
        reference_accession="ACC1",
        reference_length=100,
        query_coverage=0.9,
        reference_coverage=0.5,
        identity=0.95,
        orientation="forward",
        aligned_blocks=[(0, 90, 0, 90)],
        quality_score=0.9,
    )
    bad = MatchResult(
        reference_accession="ACC2",
        reference_length=100,
        query_coverage=0.1,
        reference_coverage=0.1,
        identity=0.4,
        orientation="forward",
        aligned_blocks=[(0, 10, 0, 10)],
        quality_score=0.2,
    )
    assert best_match([bad, good]) is good
    assert best_match([bad], min_quality=0.5) is None


def test_rank_matches_descending():
    results = [
        MatchResult(
            reference_accession="B",
            reference_length=100,
            query_coverage=0.3,
            reference_coverage=0.3,
            identity=0.3,
            orientation="forward",
            aligned_blocks=[],
            quality_score=0.3,
        ),
        MatchResult(
            reference_accession="A",
            reference_length=100,
            query_coverage=0.9,
            reference_coverage=0.9,
            identity=0.9,
            orientation="forward",
            aligned_blocks=[],
            quality_score=0.9,
        ),
    ]
    ranked = rank_matches(results)
    assert ranked[0].reference_accession == "A"


def test_gapped_alignment_splits_blocks_at_indel():
    from fasta2genbank.sequences import align_naive

    reference = "AAAACCCCGGGGTTTT"
    query = "AAAACCCCGGGTTTT"  # one deleted G
    blocks = align_naive(query, reference)
    assert len(blocks) >= 2
    assert all((q1 - q0) == (r1 - r0) for q0, q1, r0, r1 in blocks)
