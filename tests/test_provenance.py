"""Tests for annotation provenance tracking."""

from fasta2genbank.provenance import (
    EVIDENCE_LEVELS,
    PARTIAL,
    Provenance,
    UNVERIFIED,
    VERIFIED,
)


def test_provenance_defaults_to_unverified():
    p = Provenance()
    assert p.evidence_level == UNVERIFIED
    assert p.partial is False


def test_provenance_evidence_levels():
    assert VERIFIED in EVIDENCE_LEVELS
    assert PARTIAL in EVIDENCE_LEVELS
    assert UNVERIFIED in EVIDENCE_LEVELS


def test_provenance_to_qualifiers():
    p = Provenance(
        evidence_level=VERIFIED,
        reference_accession="NC_000017.11",
        alignment_identity=0.99,
        alignment_coverage=0.95,
        orientation="forward",
        notes="high-quality match",
    )
    q = p.to_qualifiers()
    assert q["db_xref"] == "ref:NC_000017.11"
    assert q["note"] == "high-quality match"


def test_provenance_invalid_evidence_level_falls_back():
    p = Provenance(evidence_level="bogus")
    assert p.evidence_level == UNVERIFIED
