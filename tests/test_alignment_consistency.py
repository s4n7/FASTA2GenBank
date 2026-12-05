"""Matching and feature transfer must share one alignment, frame and orientation."""

from __future__ import annotations

import pytest
from Bio.Seq import Seq

from fasta2genbank import sequences as sequences_module
from fasta2genbank.cds import validate_cds
from fasta2genbank.coord import (
    flip_interval,
    normalize_blocks,
    reverse_complement_blocks,
    validate_blocks,
)
from fasta2genbank.matching import MatchResult, match_query_to_reference
from fasta2genbank.sequences import (
    Sequence,
    _snap_terminal_donor,
    _trim_terminal_spurs,
    align_naive,
    parse_reference_record,
)
from fasta2genbank.transfer import _adjust_codon_start, transfer_annotations
from synth_data import (
    ThreeExonGene, genbank_text, intron, orf, rnd, revcomp, simple_feature,
)
from test_transfer import PZ780857, PZ780858, REF_FEATURES, REF_SEQ


def _subject(identifier, text):
    return Sequence(identifier, Seq(text))


# --------------------------------------------------------------------------- #
# Orientation is chosen by matching bases, not by raw aligned length
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("query", [PZ780857, PZ780858])
def test_true_forward_alignment_beats_fragmented_reverse_junk(query):
    """Reverse junk used to win (more aligned bases, ~78% identity, ~80 blocks)."""
    match = match_query_to_reference(query, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    assert match.orientation == "forward"
    assert match.identity > 0.97
    assert len(match.aligned_blocks) <= 4
    assert not match.ambiguous


def test_genuinely_reverse_query_is_still_called_reverse():
    ref = rnd(600, 1)
    query = rnd(40, 2) + revcomp(ref[100:500]) + rnd(40, 3)
    match = match_query_to_reference(query, ref, "R", len(ref))
    assert match.orientation == "reverse"
    assert match.identity == pytest.approx(1.0)


def test_orientation_uses_matching_bases_when_aligned_lengths_disagree(monkeypatch):
    """The fragmented reverse alignment covers MORE bases but matches far fewer.

    The old rule (raw aligned length) picked it; the new rule counts matches.
    """
    from fasta2genbank import matching

    ref = rnd(400, 4)
    query = ref[:200] + rnd(200, 5)
    clean = [(0, 200, 0, 200)]                                          # 200 aligned, all matching
    fragments = [(i * 4, i * 4 + 3, i * 4, i * 4 + 3) for i in range(90)]  # 270 aligned, ~random
    assert sum(e - s for s, e, _, _ in fragments) > sum(e - s for s, e, _, _ in clean)
    reverse_query = str(Seq(query).reverse_complement())

    def fake_align(q, r):
        return list(clean) if q == query else list(fragments) if q == reverse_query else []

    monkeypatch.setattr(matching, "_align_for_matching", fake_align)
    result = matching.match_query_to_reference(query, ref, "R", len(ref))
    assert result.orientation == "forward"
    assert result.aligned_blocks == clean


# --------------------------------------------------------------------------- #
# One documented block convention
# --------------------------------------------------------------------------- #
def test_reverse_blocks_are_in_original_query_frame_with_antiparallel_pairing():
    ref = rnd(500, 5)
    left = rnd(30, 6)
    query = left + revcomp(ref[120:320]) + rnd(25, 7)
    match = match_query_to_reference(query, ref, "R", len(ref))
    assert match.orientation == "reverse"
    comp = str.maketrans("ACGT", "TGCA")
    for q0, q1, r0, r1 in match.aligned_blocks:
        assert q1 - q0 == r1 - r0
        for x in range(q1 - q0):
            # query base q0+x pairs with the complement of reference base r1-1-x
            assert query[q0 + x] == ref[r1 - 1 - x].translate(comp)
    # the (single) block lies on the planted segment, allowing a few bases of
    # aligner edge slack next to low-complexity sequence
    assert len(match.aligned_blocks) == 1
    q0, q1, _, _ = match.aligned_blocks[0]
    assert len(left) - 2 <= q0 <= len(left) + 8
    assert q1 - q0 >= 190


def test_reverse_complement_blocks_is_an_involution():
    blocks = [(0, 10, 100, 110), (20, 35, 120, 135), (50, 60, 200, 210)]
    assert reverse_complement_blocks(reverse_complement_blocks(blocks, 80), 80) == sorted(blocks)
    assert flip_interval(flip_interval((7, 19), 100), 100) == (7, 19)
    assert flip_interval((0, 10), 100) == (90, 100)


def test_normalize_blocks_trims_query_overlap_and_keeps_the_diagonal():
    blocks = [(0, 50, 100, 150), (45, 90, 160, 205)]
    normalized = normalize_blocks(blocks)
    assert normalized == [(0, 50, 100, 150), (50, 90, 165, 205)]
    assert validate_blocks(normalized, 90, 300) == []


def test_validate_blocks_reports_each_kind_of_problem():
    assert validate_blocks([(0, 10, 0, 12)])  # unequal spans
    assert validate_blocks([(0, 10, 0, 10)], query_length=5)  # past the query
    assert validate_blocks([(0, 10, 0, 10)], reference_length=5)  # past the reference
    assert validate_blocks([(0, 10, 0, 10), (5, 15, 20, 30)])  # query overlap
    assert validate_blocks([(5, 5, 5, 5)])  # empty
    assert validate_blocks([(0, 10, 0, 10), (20, 30, 40, 50)], 30, 60) == []


# --------------------------------------------------------------------------- #
# Transfer uses the match's blocks; it never silently re-aligns
# --------------------------------------------------------------------------- #
def _hbb_transfer(match, **kwargs):
    ref = Sequence("NM_000518.5", Seq(REF_SEQ))
    subj = _subject("PZ780857", PZ780857)
    return transfer_annotations(
        REF_FEATURES, ref, subj, match,
        selected_features=["UTR", "CDS", "exon", "intron", "gene"], **kwargs,
    )


def test_transfer_projects_through_match_blocks_without_realigning(monkeypatch):
    match = match_query_to_reference(PZ780857, REF_SEQ, "NM_000518.5", len(REF_SEQ))

    def boom(*args, **kwargs):  # any re-alignment inside transfer would land here
        raise AssertionError("transfer_annotations must not re-align")

    monkeypatch.setattr(sequences_module, "align_naive", boom)
    monkeypatch.setattr(sequences_module, "align_by_seeds", boom)
    import fasta2genbank.transfer as transfer_module

    monkeypatch.setattr(transfer_module, "align_naive", boom, raising=False)
    features = _hbb_transfer(match)
    assert any(f.key == "CDS" for f in features)


def test_features_follow_the_blocks_that_were_handed_in():
    """Shift every block by deleting the first 10 reference-matching bases' worth of query.

    If transfer used its own alignment it would ignore the edit; since it uses
    the supplied blocks, trimming a block trims the projected feature.
    """
    match = match_query_to_reference(PZ780857, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    q0, q1, r0, r1 = match.aligned_blocks[0]
    trimmed = MatchResult(
        reference_accession=match.reference_accession,
        reference_length=match.reference_length,
        query_coverage=match.query_coverage,
        reference_coverage=match.reference_coverage,
        identity=match.identity,
        orientation=match.orientation,
        aligned_blocks=[(q0 + 10, q1, r0 + 10, r1)] + list(match.aligned_blocks[1:]),
        quality_score=match.quality_score,
    )
    exon1 = [f for f in _hbb_transfer(trimmed) if f.key == "exon"][0]
    assert exon1.start == q0 + 10  # not q0: block edge, not a fresh alignment


def test_blocks_inconsistent_with_sequences_are_rejected_not_projected():
    bogus = MatchResult(
        reference_accession="R", reference_length=len(REF_SEQ), query_coverage=0.9,
        reference_coverage=0.9, identity=0.99, orientation="forward",
        aligned_blocks=[(0, 5000, 0, 5000)], quality_score=0.9,
    )
    notes = []
    features = _hbb_transfer(bogus, diagnostics=notes)
    assert [f.key for f in features] == ["source"]
    assert any("inconsistent" in note for note in notes)


def test_threshold_uses_identity_recomputed_from_the_blocks_not_the_claim():
    """A MatchResult that *claims* 99% identity over unrelated sequence must not pass."""
    unrelated = rnd(400, 31)
    ref = rnd(400, 32)
    claim = MatchResult(
        reference_accession="R", reference_length=400, query_coverage=1.0,
        reference_coverage=1.0, identity=0.99, orientation="forward",
        aligned_blocks=[(0, 400, 0, 400)], quality_score=0.99,
    )
    notes = []
    features = transfer_annotations(
        [{"key": "gene", "start": 0, "end": 400, "strand": 1, "qualifiers": {"gene": ["X"]}, "parts": []}],
        Sequence("R", Seq(ref)), _subject("Q", unrelated), claim,
        selected_features=["gene"], diagnostics=notes,
    )
    assert [f.key for f in features] == ["source"]
    assert any("below annotation-transfer thresholds" in n for n in notes)


# --------------------------------------------------------------------------- #
# Reverse orientation end to end
# --------------------------------------------------------------------------- #
def test_reverse_orientation_projects_to_mirrored_coordinates_and_flips_strand():
    gene = ThreeExonGene()
    gb = genbank_text(gene.genomic, gene.plus_features())
    reference, parsed = parse_reference_record(gb)
    left, right = rnd(80, 7), rnd(60, 8)
    forward_query = left + gene.genomic + right
    reverse_query = revcomp(forward_query)

    out = {}
    for name, query in (("fwd", forward_query), ("rev", reverse_query)):
        match = match_query_to_reference(query, str(reference.seq), "REF1.1", reference.length)
        out[name] = (match, transfer_annotations(
            parsed, reference, _subject("Q", query), match, selected_features=["CDS"],
        ))
    assert out["fwd"][0].orientation == "forward"
    assert out["rev"][0].orientation == "reverse"
    fcds = next(f for f in out["fwd"][1] if f.key == "CDS")
    rcds = next(f for f in out["rev"][1] if f.key == "CDS")
    n = len(forward_query)
    assert fcds.strand == 1 and rcds.strand == -1
    assert (fcds.start, fcds.end) == (n - rcds.end, n - rcds.start)
    # parts mirror each other (and rcds is in minus-strand transcription order)
    assert sorted(flip_interval(p, n) for p in rcds.parts) == fcds.parts
    assert rcds.parts == sorted(rcds.parts, reverse=True)
    result = validate_cds(reverse_query, rcds.start, rcds.end, rcds.strand, rcds.qualifiers, rcds.parts)
    assert result.valid, result.errors
    assert result.translation == str(Seq(gene.cds).translate())


# --------------------------------------------------------------------------- #
# Reading frame of a 5'-truncated CDS
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "ref_codon_start,leading,expected",
    [
        (1, 0, (1, 0)),
        (1, 1, (3, 3)),   # one base missing: the first complete codon starts 2 bases in
        (1, 2, (2, 3)),
        (1, 3, (1, 3)),
        (1, 10, (3, 12)),  # the case seen in practice
        (2, 0, (2, 0)),
        (2, 1, (1, 0)),   # first mapped base is exactly the reference's first codon
        (2, 4, (1, 3)),   # offset 4 is already a codon start when the reference skips 1 base
    ],
)
def test_adjust_codon_start(ref_codon_start, leading, expected):
    assert _adjust_codon_start(ref_codon_start, leading) == expected


def _single_cds_reference(cds_seq, upstream=60, downstream=60):
    ref = rnd(upstream, 41) + cds_seq + rnd(downstream, 42)
    feats = [
        {"key": "source", "start": 0, "end": len(ref), "strand": 1,
         "qualifiers": {"mol_type": ["genomic DNA"]}, "parts": []},
        {"key": "CDS", "start": upstream, "end": upstream + len(cds_seq), "strand": 1,
         "qualifiers": {"gene": ["T"], "codon_start": ["1"], "transl_table": ["1"]}, "parts": []},
    ]
    return ref, feats, upstream


@pytest.mark.parametrize("missing", [1, 2, 3, 4, 10, 11])
def test_five_prime_truncated_cds_is_translated_in_the_reference_frame(missing):
    cds_seq = orf(100, 51)
    ref, feats, upstream = _single_cds_reference(cds_seq)
    query = ref[upstream + missing:]  # the first `missing` CDS bases are absent
    match = match_query_to_reference(query, ref, "R", len(ref))
    out = transfer_annotations(
        feats, Sequence("R", Seq(ref)), _subject("Q", query), match, selected_features=["CDS"],
    )
    cds = next(f for f in out if f.key == "CDS")
    assert cds.qualifiers["partial"].startswith("5")
    result = validate_cds(query, cds.start, cds.end, cds.strand, cds.qualifiers, cds.parts)
    assert result.valid, result.errors
    first_codon_offset = (3 - missing % 3) % 3  # bases to skip before a whole codon
    expected_protein = str(Seq(cds_seq[missing + first_codon_offset:]).translate())
    assert result.translation == expected_protein
    assert result.codon_start == first_codon_offset + 1
    assert result.internal_stop_codon is False


def test_complete_cds_keeps_codon_start_unchanged():
    cds_seq = orf(60, 52)
    ref, feats, _ = _single_cds_reference(cds_seq)
    match = match_query_to_reference(ref, ref, "R", len(ref))
    out = transfer_annotations(
        feats, Sequence("R", Seq(ref)), _subject("Q", ref), match, selected_features=["CDS"],
    )
    cds = next(f for f in out if f.key == "CDS")
    assert cds.qualifiers["codon_start"] == "1"
    assert "partial" not in cds.qualifiers


# --------------------------------------------------------------------------- #
# Alignment clean-up that the transfer tests depend on
# --------------------------------------------------------------------------- #
def test_terminal_cluster_of_tiny_fragments_is_trimmed_as_a_group():
    """Each fragment is >= 67% identical alone, but together they are ~63%."""
    q, r = PZ780857.upper(), REF_SEQ.upper()
    blocks = align_naive(q, r)
    assert blocks[-1][1] <= 515  # the 4-fragment tail (518..534) is gone
    assert len(blocks) == 2


def test_trailing_cluster_trimming_keeps_a_genuine_small_terminal_exon():
    ref = rnd(400, 61)
    query = ref[:300] + rnd(25, 62) + ref[300:330]
    # a clean 30 bp terminal block (exact match) must survive
    blocks = [(0, 300, 0, 300), (325, 355, 300, 330)]
    assert _trim_terminal_spurs(query, ref, blocks) == blocks


def test_terminal_donor_snap_pulls_exon_end_back_in_spliced_alignments():
    e1, e2 = rnd(100, 71), rnd(100, 72)
    e3 = "GC" + rnd(100, 73)  # the next reference exon begins with G
    ref = e1 + e2 + e3
    comp = str.maketrans("ACGT", "TGCA")
    # Intron 2 donor "GT...": only its first base (G) coincides with e3's first
    # base; every later base is chosen to MISMATCH e3, so the aligner overshoots
    # by exactly one base.
    tail = "GT" + e3[2:42].translate(comp)
    query = rnd(20, 74) + e1 + intron(80, 75) + e2 + tail
    blocks = align_naive(query, ref)
    last = blocks[-1]
    assert last[3] == len(e1) + len(e2)  # ends at the exon boundary, not one base further
    assert query[last[1] : last[1] + 2] == "GT"


def test_terminal_donor_snap_never_touches_unspliced_alignments():
    ref = rnd(300, 81)
    query = ref[:200] + "GT" + rnd(60, 82)  # a flank that happens to start with GT, no intron gap
    before = [(0, 200, 0, 200)]
    assert _snap_terminal_donor(query, ref, before) == before
