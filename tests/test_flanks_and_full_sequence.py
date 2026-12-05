"""The whole query is kept; annotations are transferred only over aligned regions."""

from __future__ import annotations

from io import StringIO

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.provenance import INFERRED
from fasta2genbank.sequences import Sequence, parse_reference_record
from fasta2genbank.transfer import transfer_annotations
from synth_data import ThreeExonGene, genbank_text, orf, revcomp, rnd, simple_feature
from test_transfer import PZ780857, REF_FEATURES, REF_SEQ

GENE = ThreeExonGene()
LEFT, RIGHT = rnd(120, 7), rnd(90, 8)


def _run(query, genomic=None, feats=None, selected=("CDS", "gene", "exon", "intron", "UTR")):
    genomic = genomic or GENE.genomic
    feats = feats or GENE.plus_features()
    reference, parsed = parse_reference_record(genbank_text(genomic, feats))
    match = match_query_to_reference(query, genomic, "REF1.1", len(genomic))
    notes = []
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match,
                               selected_features=list(selected), diagnostics=notes)
    return match, out, notes


def _aligned_query_intervals(match):
    return [(q0, q1) for q0, q1, _, _ in match.aligned_blocks]


def _inside(feature_parts, intervals):
    return all(any(s >= a and e <= b for a, b in intervals) for s, e in feature_parts)


@pytest.mark.parametrize("flip", [False, True])
def test_genbank_origin_is_the_complete_query_including_flanks(flip):
    query = LEFT + GENE.genomic + RIGHT
    if flip:
        query = revcomp(query)
    match, out, _ = _run(query)
    text = build_genbank_record("Q", query, out)
    ok, errors, _ = validate_genbank_record(text)
    assert ok, errors
    record = SeqIO.read(StringIO(text), "genbank")
    assert str(record.seq) == query  # every base, in the original orientation
    assert len(record.seq) == len(LEFT) + GENE.length + len(RIGHT)
    source = next(f for f in record.features if f.type == "source")
    assert (int(source.location.start), int(source.location.end)) == (0, len(query))


@pytest.mark.parametrize("flip", [False, True])
def test_features_lie_only_within_aligned_regions(flip):
    query = LEFT + GENE.genomic + RIGHT
    if flip:
        query = revcomp(query)
    match, out, _ = _run(query)
    intervals = _aligned_query_intervals(match)
    transferred = [f for f in out if f.key != "source"]
    assert transferred
    for feature in transferred:
        assert _inside(feature.intervals(), intervals), (feature.key, feature.start, feature.end)
    # and nothing is placed on the flanks
    n = len(query)
    left_flank = (0, len(RIGHT) if flip else len(LEFT))
    right_flank = (n - (len(LEFT) if flip else len(RIGHT)), n)
    for feature in transferred:
        assert feature.start >= left_flank[1] and feature.end <= right_flank[0]


def test_unaligned_flank_bases_are_preserved_exactly_including_ambiguity_codes():
    flank = "NNNNRYKM" + rnd(60, 9)
    query = flank + GENE.genomic + rnd(40, 10)
    _, out, _ = _run(query)
    text = build_genbank_record("Q", query, out)
    assert str(SeqIO.read(StringIO(text), "genbank").seq) == query.upper()


def test_lowercase_input_is_preserved_as_uppercase_bases():
    query = (LEFT + GENE.genomic + RIGHT).lower()
    match = match_query_to_reference(query, GENE.genomic, "REF1.1", GENE.length)
    assert match.identity == pytest.approx(1.0)
    text = build_genbank_record("Q", query, [])
    assert str(SeqIO.read(StringIO(text), "genbank").seq) == query.upper()


# --------------------------------------------------------------------------- #
# Documented minimum query coverage (>= 50%): below it, source-only, nothing lost
# --------------------------------------------------------------------------- #
def test_query_that_is_mostly_unaligned_gets_a_source_record_with_the_whole_sequence_and_a_reason():
    query = rnd(800, 11) + GENE.genomic + rnd(800, 12)  # ~27% aligned
    match, out, notes = _run(query)
    assert [f.key for f in out] == ["source"]
    assert (out[0].start, out[0].end) == (0, len(query))
    assert any("below annotation-transfer thresholds" in n for n in notes)
    text = build_genbank_record("Q", query, out)
    assert str(SeqIO.read(StringIO(text), "genbank").seq) == query


def test_coverage_gate_boundary_is_unchanged():
    # exactly 50% aligned passes; just under does not
    half = rnd(GENE.length, 13)
    assert any(f.key == "CDS" for f in _run(half + GENE.genomic)[1])
    assert not any(f.key == "CDS" for f in _run(rnd(GENE.length + 40, 13) + GENE.genomic)[1])


# --------------------------------------------------------------------------- #
# The one inference that crosses into an unaligned flank is explicit
# --------------------------------------------------------------------------- #
def test_inferred_partial_intron_over_the_flank_is_labelled_and_reported():
    reference = Sequence("NM_000518.5", Seq(REF_SEQ))
    subject = Sequence("PZ780857", Seq(PZ780857))
    match = match_query_to_reference(PZ780857, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    notes = []
    out = transfer_annotations(REF_FEATURES, reference, subject, match,
                               selected_features=["UTR", "CDS", "exon", "intron", "gene"], diagnostics=notes)
    last_aligned_end = max(q1 for _, q1, _, _ in match.aligned_blocks)
    beyond = [f for f in out if f.key != "source" and f.end > last_aligned_end]
    assert {f.key for f in beyond} == {"intron", "gene"}
    intron = next(f for f in beyond if f.key == "intron")
    assert intron.provenance.evidence_level == INFERRED
    assert "not aligned" in intron.provenance.notes
    gene = next(f for f in beyond if f.key == "gene")
    assert "unaligned flank" in gene.provenance.notes
    assert any("Inferred a partial intron" in n for n in notes)
    # sequence length unchanged
    assert next(f for f in out if f.key == "source").end == len(PZ780857)


def test_no_inference_is_made_when_the_flank_does_not_start_with_a_donor_motif():
    tail = "ACGT" + rnd(18, 14)
    query = PZ780857[: len(PZ780857) - 22] + tail
    reference = Sequence("NM_000518.5", Seq(REF_SEQ))
    match = match_query_to_reference(query, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    out = transfer_annotations(REF_FEATURES, reference, Sequence("Q", Seq(query)), match,
                               selected_features=["intron", "gene", "exon"])
    assert not any(f.provenance.evidence_level == INFERRED and f.end > max(q1 for _, q1, _, _ in match.aligned_blocks)
                   for f in out)
