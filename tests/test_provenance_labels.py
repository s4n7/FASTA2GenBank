"""Computational checks must not be labelled as biological verification."""

from __future__ import annotations

import pandas as pd
import pytest
from Bio.Seq import Seq

from fasta2genbank import provenance
from fasta2genbank.editor import (
    EDITOR_COLUMNS,
    PROVENANCE_COLUMN,
    _provenance_from_cell,
    _provenance_to_cell,
    features_to_rows,
    rows_to_features,
)
from fasta2genbank.features import Feature
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.provenance import (
    ALIGNMENT_SUPPORTED,
    EVIDENCE_LEVELS,
    INFERRED,
    NO_ALIGNMENT_SUPPORT,
    PARTIALLY_SUPPORTED,
    Provenance,
    normalize_evidence_level,
)
from fasta2genbank.sequences import Sequence
from fasta2genbank.transfer import transfer_annotations
from synth_data import orf, rnd
from test_transfer import PZ780857, REF_FEATURES, REF_SEQ

MISLEADING = ("verified", "unverified")


def test_no_level_value_claims_verification():
    for level in EVIDENCE_LEVELS:
        assert level not in MISLEADING
        assert "verif" not in level


def test_level_values_describe_computational_support():
    assert ALIGNMENT_SUPPORTED == "alignment_supported"
    assert PARTIALLY_SUPPORTED == "partially_supported"
    assert NO_ALIGNMENT_SUPPORT == "no_alignment_support"
    assert INFERRED == "inferred"


def test_module_documents_that_levels_are_not_biological_verification():
    doc = provenance.__doc__.lower()
    assert "computational" in doc
    assert "not" in doc and "verified" in doc


@pytest.mark.parametrize(
    "legacy,current",
    [("verified", ALIGNMENT_SUPPORTED), ("partial", PARTIALLY_SUPPORTED),
     ("unverified", NO_ALIGNMENT_SUPPORT), ("VERIFIED", ALIGNMENT_SUPPORTED)],
)
def test_legacy_spellings_are_still_accepted_but_mapped_to_honest_labels(legacy, current):
    assert Provenance(evidence_level=legacy).evidence_level == current
    assert normalize_evidence_level(legacy) == current


def test_legacy_constant_names_still_import_and_hold_the_honest_values():
    assert provenance.VERIFIED == ALIGNMENT_SUPPORTED
    assert provenance.PARTIAL == PARTIALLY_SUPPORTED
    assert provenance.UNVERIFIED == NO_ALIGNMENT_SUPPORT


@pytest.mark.parametrize("junk", ["", None, "bogus", "experimentally_verified"])
def test_unrecognised_levels_fall_back_to_the_weakest_never_the_strongest(junk):
    assert Provenance(evidence_level=junk).evidence_level == NO_ALIGNMENT_SUPPORT


def test_editor_cell_never_contains_the_word_verified():
    for level in EVIDENCE_LEVELS:
        cell = _provenance_to_cell(Provenance(evidence_level=level, alignment_identity=0.99))
        assert "verified" not in cell.lower()


def test_editor_cell_round_trips_every_current_level():
    for level in EVIDENCE_LEVELS:
        cell = _provenance_to_cell(Provenance(evidence_level=level, alignment_identity=0.5, partial=True))
        parsed = _provenance_from_cell(cell)
        assert parsed.evidence_level == level
        assert parsed.partial is True


def test_editor_reads_cells_written_with_legacy_labels():
    assert _provenance_from_cell("verified | id=99% | cov=95%").evidence_level == ALIGNMENT_SUPPORTED
    assert _provenance_from_cell("unverified").evidence_level == NO_ALIGNMENT_SUPPORT


def test_provenance_survives_the_editor_round_trip_with_new_labels():
    feature = Feature("gene", 0, 100, 1, "Transferred", {"gene": "X"},
                      provenance=Provenance(evidence_level=INFERRED, alignment_identity=0.9))
    rebuilt, errors = rows_to_features(pd.DataFrame(features_to_rows([feature]), columns=EDITOR_COLUMNS), "S")
    assert not errors
    assert rebuilt[0].provenance.evidence_level == INFERRED


# --------------------------------------------------------------------------- #
# What transfer actually assigns
# --------------------------------------------------------------------------- #
def _hbb_features():
    ref = Sequence("NM_000518.5", Seq(REF_SEQ))
    subj = Sequence("PZ780857", Seq(PZ780857))
    match = match_query_to_reference(PZ780857, REF_SEQ, "NM_000518.5", len(REF_SEQ))
    return transfer_annotations(
        REF_FEATURES, ref, subj, match, selected_features=["UTR", "CDS", "exon", "intron", "gene"],
    )


def test_transferred_features_use_only_honest_labels():
    for feature in _hbb_features():
        assert feature.provenance.evidence_level in EVIDENCE_LEVELS
        assert feature.provenance.evidence_level not in MISLEADING


def test_derived_introns_and_utrs_are_labelled_inferred_not_supported():
    features = _hbb_features()
    derived = [f for f in features if f.key in ("intron", "5'UTR", "3'UTR")]
    assert derived
    for feature in derived:
        assert feature.provenance.evidence_level == INFERRED, feature.key
        assert feature.provenance.notes  # says why


def test_utr_provenance_is_not_the_shared_cds_object():
    features = _hbb_features()
    cds = next(f for f in features if f.key == "CDS")
    utr = next(f for f in features if f.key == "5'UTR")
    assert utr.provenance is not cds.provenance
    assert cds.provenance.evidence_level != INFERRED


def test_a_fully_mapped_complete_feature_is_alignment_supported():
    cds_seq = orf(60, 5)
    ref = rnd(100, 1) + cds_seq + rnd(100, 2)
    feats = [
        {"key": "source", "start": 0, "end": len(ref), "strand": 1, "qualifiers": {"mol_type": ["genomic DNA"]}, "parts": []},
        {"key": "CDS", "start": 100, "end": 100 + len(cds_seq), "strand": 1,
         "qualifiers": {"gene": ["T"], "codon_start": ["1"]}, "parts": []},
    ]
    # Unaligned flanks (still within the documented >=50% query-coverage gate)
    # must not demote a feature that is fully supported.
    query = rnd(100, 3) + ref + rnd(100, 4)
    match = match_query_to_reference(query, ref, "R", len(ref))
    out = transfer_annotations(feats, Sequence("R", Seq(ref)), Sequence("Q", Seq(query)), match, selected_features=["CDS"])
    cds = next(f for f in out if f.key == "CDS")
    assert cds.provenance.evidence_level == ALIGNMENT_SUPPORTED
    assert cds.provenance.notes == ""


def test_a_feature_only_partly_covered_is_partially_supported():
    cds_seq = orf(60, 5)
    ref = rnd(50, 1) + cds_seq + rnd(50, 2)
    feats = [
        {"key": "source", "start": 0, "end": len(ref), "strand": 1, "qualifiers": {"mol_type": ["genomic DNA"]}, "parts": []},
        {"key": "CDS", "start": 50, "end": 50 + len(cds_seq), "strand": 1,
         "qualifiers": {"gene": ["T"], "codon_start": ["1"]}, "parts": []},
    ]
    query = ref[:50 + 90]  # query ends part-way through the CDS
    match = match_query_to_reference(query, ref, "R", len(ref))
    notes = []
    out = transfer_annotations(feats, Sequence("R", Seq(ref)), Sequence("Q", Seq(query)), match,
                               selected_features=["CDS"], diagnostics=notes)
    cds = next(f for f in out if f.key == "CDS")
    assert cds.provenance.evidence_level == PARTIALLY_SUPPORTED
    assert cds.provenance.partial
    assert cds.qualifiers["partial"].endswith("3")


def test_source_only_fallback_is_labelled_no_alignment_support():
    ref = rnd(300, 1)
    query = rnd(300, 2)  # unrelated
    match = match_query_to_reference(query, ref, "R", len(ref))
    out = transfer_annotations([], Sequence("R", Seq(ref)), Sequence("Q", Seq(query)), match)
    assert out[0].provenance.evidence_level == NO_ALIGNMENT_SUPPORT


def test_identical_sequence_shortcut_is_alignment_supported_and_says_so():
    seq = rnd(200, 9)
    feats = [{"key": "gene", "start": 0, "end": 200, "strand": 1, "qualifiers": {"gene": ["G"]}, "parts": []}]
    out = transfer_annotations(feats, Sequence("R", Seq(seq)), Sequence("R", Seq(seq)))
    assert out[0].provenance.evidence_level == ALIGNMENT_SUPPORTED
    assert "identical" in out[0].provenance.notes


def test_summary_note_uses_the_honest_label():
    text = Provenance(evidence_level=ALIGNMENT_SUPPORTED, reference_accession="NM_1.1").summary_note()
    assert "evidence=alignment_supported" in text
    assert "verified" not in text
