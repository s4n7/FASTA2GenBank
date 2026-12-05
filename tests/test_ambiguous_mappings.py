"""Ambiguous / repetitive mappings must be reported and withheld, never guessed."""

from __future__ import annotations

import pytest
from Bio.Seq import Seq

from fasta2genbank.matching import MatchResult, match_query_to_reference
from fasta2genbank.sequences import Sequence
from fasta2genbank.transfer import transfer_annotations
from synth_data import ThreeExonGene, genbank_text, revcomp, rnd

UNIT = rnd(80, 21)


def _source(length):
    return {"key": "source", "start": 0, "end": length, "strand": 1,
            "qualifiers": {"mol_type": ["genomic DNA"]}, "parts": []}


def _misc(start, end, note="x"):
    return {"key": "misc_feature", "start": start, "end": end, "strand": 1,
            "qualifiers": {"note": [note]}, "parts": []}


def _transfer(ref_seq, query, feats, **kw):
    match = match_query_to_reference(query, ref_seq, "REF", len(ref_seq))
    notes = []
    out = transfer_annotations(
        feats, Sequence("REF", Seq(ref_seq)), Sequence("Q", Seq(query)), match,
        selected_features=["misc_feature", "gene", "CDS", "exon"], diagnostics=notes, **kw,
    )
    return match, out, notes


# --------------------------------------------------------------------------- #
# Repeated reference sequence
# --------------------------------------------------------------------------- #
def test_query_matching_three_identical_reference_copies_is_ambiguous():
    ref = rnd(100, 22) + UNIT + rnd(40, 23) + UNIT + rnd(40, 24) + UNIT + rnd(100, 25)
    match = match_query_to_reference(UNIT, ref, "R", len(ref))
    assert match.ambiguous
    assert any("not unique" in reason for reason in match.ambiguity_reasons)
    assert match.identity == pytest.approx(1.0)  # the alignment itself is perfect


@pytest.mark.parametrize("annotated_copy_start", [100, 220, 340])
def test_annotation_is_withheld_whichever_copy_it_sits_on(annotated_copy_start):
    """Previously the first copy was picked silently; annotation on it transferred."""
    ref = rnd(100, 22) + UNIT + rnd(40, 23) + UNIT + rnd(40, 24) + UNIT + rnd(100, 25)
    feats = [_source(len(ref)), _misc(annotated_copy_start, annotated_copy_start + 80)]
    _, out, notes = _transfer(ref, UNIT, feats)
    assert [f.key for f in out] == ["source"]
    assert out[0].provenance.evidence_level == "no_alignment_support"
    assert any("Ambiguous or repetitive mapping" in n for n in notes)


def test_ambiguity_message_is_user_visible_in_provenance_notes():
    ref = rnd(100, 22) + UNIT + rnd(40, 23) + UNIT + rnd(100, 25)
    _, out, _ = _transfer(ref, UNIT, [_source(len(ref)), _misc(100, 180)])
    assert "Ambiguous or repetitive mapping" in out[0].provenance.notes
    assert len(out[0].qualifiers) == 1  # source-only: the full sequence is still kept


# --------------------------------------------------------------------------- #
# Duplicated query segment
# --------------------------------------------------------------------------- #
def test_query_carrying_two_copies_of_a_single_reference_segment_is_ambiguous():
    x = rnd(120, 31)
    ref = rnd(100, 32) + x + rnd(100, 33)
    query = x + rnd(30, 34) + x
    match = match_query_to_reference(query, ref, "R", len(ref))
    assert match.ambiguous
    assert match.orientation == "forward"  # the junk reverse alignment no longer wins


# --------------------------------------------------------------------------- #
# Orientation ambiguity
# --------------------------------------------------------------------------- #
def test_palindromic_query_has_ambiguous_orientation_and_is_not_transferred():
    half = rnd(60, 41)
    palindrome = half + revcomp(half)
    ref = rnd(100, 42) + palindrome + rnd(100, 43)
    match, out, notes = _transfer(ref, palindrome, [_source(len(ref)), _misc(100, 160)])
    assert match.ambiguous
    assert any("both orientations" in reason for reason in match.ambiguity_reasons)
    assert match.orientation in ("forward", "reverse")  # still reported, as before
    assert [f.key for f in out] == ["source"]
    assert any("strand cannot be assigned" in n for n in notes)


def test_match_result_without_ambiguity_fields_still_works_for_old_callers():
    """MatchResult gained defaulted fields; the original 8-field constructor still works."""
    result = MatchResult("R", 100, 1.0, 1.0, 1.0, "forward", [(0, 100, 0, 100)], 1.0)
    assert result.ambiguous is False
    assert result.ambiguity_reasons == []
    assert result.repetitive_query_intervals == []


# --------------------------------------------------------------------------- #
# False-positive guards: legitimate unique and paralog-consistent matches
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("flip", [False, True])
def test_unique_sequence_with_unaligned_flanks_is_not_ambiguous(flip):
    ref = rnd(600, 51)
    query = rnd(150, 52) + ref + rnd(120, 53)
    if flip:
        query = revcomp(query)
    match = match_query_to_reference(query, ref, "R", len(ref))
    assert not match.ambiguous
    assert match.repetitive_query_intervals == []


def test_query_identical_to_reference_with_internal_paralogs_is_not_ambiguous():
    ref = rnd(200, 61) + UNIT + rnd(60, 62) + UNIT + rnd(200, 63)
    assert not match_query_to_reference(ref, ref, "R", len(ref)).ambiguous


def test_query_carrying_the_same_number_of_copies_as_the_reference_is_not_ambiguous():
    ref = rnd(200, 61) + UNIT + rnd(60, 62) + UNIT + rnd(200, 63)
    query = rnd(100, 64) + UNIT + rnd(60, 62) + UNIT + rnd(100, 65)
    match = match_query_to_reference(query, ref, "R", len(ref))
    assert not match.ambiguous


def test_real_hbb_sequences_are_not_flagged_ambiguous():
    from test_transfer import PZ780857, PZ780858, REF_SEQ

    for query in (PZ780857, PZ780858):
        assert not match_query_to_reference(query, REF_SEQ, "NM", len(REF_SEQ)).ambiguous


def test_unambiguous_multi_exon_transfer_is_unaffected():
    gene = ThreeExonGene()
    from fasta2genbank.sequences import parse_reference_record

    reference, parsed = parse_reference_record(genbank_text(gene.genomic, gene.plus_features()))
    query = rnd(80, 7) + gene.genomic + rnd(60, 8)
    match = match_query_to_reference(query, str(reference.seq), "REF1.1", reference.length)
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match,
                               selected_features=["CDS", "gene"])
    assert {f.key for f in out} == {"source", "gene", "CDS"}


# --------------------------------------------------------------------------- #
# Partly repetitive: only features inside the repeat are withheld
# --------------------------------------------------------------------------- #
def test_feature_inside_a_repeat_is_skipped_but_unique_features_are_kept():
    repeat = rnd(60, 71)
    u1, u2, u3 = rnd(300, 72), rnd(300, 73), rnd(300, 74)
    ref = u1 + repeat + u2 + repeat + u3  # the repeat occurs twice in the reference
    query = u1 + repeat + u2             # but the query carries one copy
    feats = [
        _source(len(ref)),
        {"key": "gene", "start": 0, "end": 300, "strand": 1, "qualifiers": {"gene": ["UNIQ"]}, "parts": []},
        _misc(300, 360, "in the repeat"),
    ]
    match, out, notes = _transfer(ref, query, feats)
    assert not match.ambiguous  # most of the query is unique
    assert match.repetitive_query_intervals  # but the repeat is marked
    keys = [(f.key, f.start, f.end) for f in out]
    assert ("gene", 0, 300) in keys
    assert not any(f.key == "misc_feature" for f in out)
    assert any("also matches other places" in n and "misc_feature" in n for n in notes)


def test_repetitive_intervals_use_the_original_query_frame_for_reverse_matches():
    repeat = rnd(60, 71)
    u1, u2, u3 = rnd(300, 72), rnd(300, 73), rnd(300, 74)
    ref = u1 + repeat + u2 + repeat + u3
    forward = u1 + repeat + u2
    reverse = revcomp(forward)
    mf = match_query_to_reference(forward, ref, "R", len(ref))
    mr = match_query_to_reference(reverse, ref, "R", len(ref))
    assert mr.orientation == "reverse"
    n = len(forward)
    mirrored = sorted((n - e, n - s) for s, e in mf.repetitive_query_intervals)
    assert [tuple(iv) for iv in mr.repetitive_query_intervals] == mirrored
