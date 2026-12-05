"""Joined/compound feature locations: coordinates, strands, order and fuzzy ends."""

from __future__ import annotations

from io import StringIO

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from fasta2genbank.cds import validate_cds
from fasta2genbank.editor import EDITOR_COLUMNS, features_to_rows, rows_to_features
from fasta2genbank.export import build_table_text
from fasta2genbank.features import Feature, validate_table
from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.sequences import Sequence, parse_reference_record
from fasta2genbank.transfer import transfer_annotations
from synth_data import (
    ThreeExonGene, genbank_text, joined_feature, revcomp, rnd, simple_feature,
)


def _parse(text):
    return parse_reference_record(text)


def _hand_written_genbank(feature_lines: str, seq: str) -> str:
    body = "".join(f"{i + 1:>9} {seq[i:i + 60].lower()}\n" for i in range(0, len(seq), 60))
    return (
        f"LOCUS       {'T1':<16} {len(seq):>11} bp    DNA     linear   PLN 01-JAN-2020\n"
        "DEFINITION  t.\nACCESSION   T1\nVERSION     T1.1\nFEATURES             Location/Qualifiers\n"
        f"     source          1..{len(seq)}\n                     /mol_type=\"genomic DNA\"\n"
        f"{feature_lines}ORIGIN\n{body}//\n"
    )


# --------------------------------------------------------------------------- #
# Reference parsing: fuzzy ends and mixed strands are no longer dropped
# --------------------------------------------------------------------------- #
def test_parser_reports_partial_ends_on_the_plus_strand():
    seq = rnd(400, 1)
    text = _hand_written_genbank(
        "     CDS             join(<101..160,201..>260)\n                     /gene=\"p\"\n", seq)
    _, parsed = _parse(text)
    cds = next(p for p in parsed if p["key"] == "CDS")
    assert cds["partial"] == "53"
    assert cds["parts"] == [(100, 160), (200, 260)]
    assert cds["strand"] == 1 and not cds["mixed_strand"]


def test_parser_maps_fuzzy_ends_to_transcriptional_five_and_three_prime_on_the_minus_strand():
    seq = rnd(400, 2)
    text = _hand_written_genbank(
        "     CDS             complement(join(<101..160,201..260,301..>330))\n"
        "                     /gene=\"m\"\n", seq)
    _, parsed = _parse(text)
    cds = next(p for p in parsed if p["key"] == "CDS")
    # '>330' is the high-coordinate end = the 5' end of a minus-strand feature
    assert cds["partial"] == "53"
    assert cds["parts"] == [(300, 330), (200, 260), (100, 160)]  # transcription order
    assert cds["strand"] == -1


@pytest.mark.parametrize(
    "loc,expected",
    [("1..100", "00"), ("<1..100", "50"), ("1..>100", "03"),
     ("complement(<1..100)", "03"), ("complement(1..>100)", "50")],
)
def test_parser_partial_flag_for_simple_locations(loc, expected):
    seq = rnd(300, 3)
    text = _hand_written_genbank(f"     misc_feature    {loc}\n                     /note=\"x\"\n", seq)
    _, parsed = _parse(text)
    assert next(p for p in parsed if p["key"] == "misc_feature")["partial"] == expected


def test_mixed_strand_compound_location_is_flagged_not_silently_flattened():
    seq = rnd(400, 4)
    text = _hand_written_genbank(
        "     CDS             join(complement(10..20),50..60)\n                     /gene=\"mixed\"\n", seq)
    _, parsed = _parse(text)
    cds = next(p for p in parsed if p["key"] == "CDS")
    assert cds["mixed_strand"] is True


def test_transfer_skips_a_mixed_strand_feature_with_a_message():
    seq = rnd(400, 4)
    text = _hand_written_genbank(
        "     CDS             join(complement(10..20),50..60)\n                     /gene=\"mixed\"\n"
        "     gene            100..200\n                     /gene=\"ok\"\n", seq)
    reference, parsed = _parse(text)
    query = rnd(50, 5) + seq + rnd(50, 6)
    match = match_query_to_reference(query, seq, "T1.1", len(seq))
    notes = []
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match,
                               selected_features=["CDS", "gene"], diagnostics=notes)
    assert [f.key for f in out].count("CDS") == 0
    assert any(f.key == "gene" for f in out)
    assert any("mixes plus- and minus-strand" in n for n in notes)


def test_reference_partial_marker_survives_transfer():
    cds_start, cds_end = 100, 300
    seq = rnd(500, 5)
    text = _hand_written_genbank(
        f"     CDS             <{cds_start + 1}..{cds_end}\n                     /gene=\"p\"\n"
        "                     /codon_start=1\n", seq)
    reference, parsed = _parse(text)
    query = rnd(50, 6) + seq + rnd(50, 7)
    match = match_query_to_reference(query, seq, "T1.1", len(seq))
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match, selected_features=["CDS"])
    cds = next(f for f in out if f.key == "CDS")
    assert cds.qualifiers["partial"] == "50"
    assert "<" in build_table_text("Q", [cds])


def test_identical_sequence_shortcut_keeps_reference_partial_markers():
    seq = rnd(300, 8)
    text = _hand_written_genbank("     CDS             <11..>90\n                     /gene=\"p\"\n", seq)
    reference, parsed = _parse(text)
    out = transfer_annotations(parsed, reference, Sequence(reference.identifier, Seq(seq)),
                               selected_features=["CDS"])
    cds = next(f for f in out if f.key == "CDS")
    assert cds.qualifiers["partial"] == "53"


# --------------------------------------------------------------------------- #
# Multi-exon projection keeps parts, order and strand
# --------------------------------------------------------------------------- #
GENE = ThreeExonGene()


@pytest.mark.parametrize("flip_query", [False, True])
@pytest.mark.parametrize("reference_strand", ["plus", "minus"])
def test_three_exon_cds_projects_with_correct_parts_strand_and_protein(reference_strand, flip_query):
    if reference_strand == "plus":
        genomic, feats = GENE.genomic, GENE.plus_features()
    else:
        genomic, feats = GENE.minus_genomic(), GENE.minus_features()
    reference, parsed = _parse(genbank_text(genomic, feats))
    flanked = rnd(80, 7) + genomic + rnd(60, 8)
    query = revcomp(flanked) if flip_query else flanked
    match = match_query_to_reference(query, genomic, "REF1.1", len(genomic))
    assert match.orientation == ("reverse" if flip_query else "forward")
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match,
                               selected_features=["CDS", "gene"])
    cds = next(f for f in out if f.key == "CDS")

    expected_strand = (1 if reference_strand == "plus" else -1) * (-1 if flip_query else 1)
    assert cds.strand == expected_strand
    assert len(cds.parts) == 3
    assert cds.parts == sorted(cds.parts, reverse=(cds.strand == -1))  # transcription order
    assert [e - s for s, e in sorted(cds.parts)] in ([90, 90, 84], [84, 90, 90])
    assert cds.start == min(s for s, _ in cds.parts) and cds.end == max(e for _, e in cds.parts)
    result = validate_cds(query, cds.start, cds.end, cds.strand, cds.qualifiers, cds.parts)
    assert result.valid, result.errors
    assert result.translation == str(Seq(GENE.cds).translate())
    assert not result.warnings


def test_joined_cds_exports_to_genbank_that_parses_back_to_the_same_location():
    reference, parsed = _parse(genbank_text(GENE.minus_genomic(), GENE.minus_features()))
    query = rnd(80, 7) + GENE.minus_genomic() + rnd(60, 8)
    match = match_query_to_reference(query, GENE.minus_genomic(), "REF1.1", len(GENE.minus_genomic()))
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match, selected_features=["CDS"])
    cds = next(f for f in out if f.key == "CDS")
    text = build_genbank_record("Q", query, out)
    assert "complement(join(" in text
    ok, errors, _ = validate_genbank_record(text)
    assert ok, errors
    back = next(f for f in SeqIO.read(StringIO(text), "genbank").features if f.type == "CDS")
    assert back.location.strand == -1
    assert [(int(p.start), int(p.end)) for p in back.location.parts] == cds.parts
    assert str(back.extract(Seq(query)).translate()) == str(Seq(GENE.cds).translate())


# --------------------------------------------------------------------------- #
# Fuzzy ends on compound locations (table + GenBank)
# --------------------------------------------------------------------------- #
def test_partial_markers_sit_on_the_first_and_last_part_in_transcription_order():
    minus = Feature("CDS", 0, 120, -1, "Manual", {"partial": "53", "codon_start": "1"}, parts=[(80, 120), (0, 30)])
    plus = Feature("CDS", 0, 120, 1, "Manual", {"partial": "53", "codon_start": "1"}, parts=[(0, 30), (80, 120)])
    assert build_table_text("S", [minus]).splitlines()[1:3] == [">120\t81\tCDS", "30\t<1"]
    assert build_table_text("S", [plus]).splitlines()[1:3] == ["<1\t30\tCDS", "81\t>120"]
    assert "complement(join(<1..30,81..>120))" in build_genbank_record("S", rnd(150, 9), [minus])
    assert "join(<1..30,81..>120)" in build_genbank_record("S", rnd(150, 9), [plus])


# --------------------------------------------------------------------------- #
# Validation of compound features
# --------------------------------------------------------------------------- #
def test_genbank_writer_rejects_parts_in_the_wrong_order_for_the_strand():
    wrong_minus = Feature("CDS", 0, 120, -1, "Manual", {}, parts=[(0, 30), (80, 120)])
    wrong_plus = Feature("CDS", 0, 120, 1, "Manual", {}, parts=[(80, 120), (0, 30)])
    overlap = Feature("CDS", 0, 120, 1, "Manual", {}, parts=[(0, 90), (80, 120)])
    for feature in (wrong_minus, wrong_plus, overlap):
        with pytest.raises(ValueError, match="overlap or are not in"):
            build_genbank_record("S", rnd(150, 9), [feature])


def test_outer_coordinates_must_match_the_extent_of_the_parts():
    bad = Feature("CDS", 0, 200, 1, "Manual", {}, parts=[(0, 30), (80, 120)])
    assert any("outer coordinates must match" in e for e in bad.is_valid())
    good = Feature("CDS", 0, 120, 1, "Manual", {}, parts=[(0, 30), (80, 120)])
    assert good.is_valid() == []


def test_two_isoforms_with_the_same_outer_bounds_are_not_duplicates():
    iso1 = Feature("mRNA", 0, 120, 1, "Manual", {"product": "p"}, parts=[(0, 30), (80, 120)])
    iso2 = Feature("mRNA", 0, 120, 1, "Manual", {"product": "p"}, parts=[(0, 50), (80, 120)])
    assert validate_table([iso1, iso2], "S", sequence_length=200) == []
    same = Feature("mRNA", 0, 120, 1, "Manual", {"product": "p"}, parts=[(0, 30), (80, 120)])
    assert any("Duplicate" in e for e in validate_table([iso1, same], "S", sequence_length=200))


# --------------------------------------------------------------------------- #
# Editor: joined features are not merged and blank-Join rows still attach
# --------------------------------------------------------------------------- #
def test_editor_keeps_isoforms_with_identical_outer_bounds_separate():
    iso1 = Feature("mRNA", 0, 120, 1, "Manual", {"product": "p"}, parts=[(0, 30), (80, 120)])
    iso2 = Feature("mRNA", 0, 120, 1, "Manual", {"product": "p"}, parts=[(0, 50), (80, 120)])
    rebuilt, errors = rows_to_features(pd.DataFrame(features_to_rows([iso1, iso2]), columns=EDITOR_COLUMNS), "S")
    assert not errors
    assert [f.parts for f in rebuilt] == [[(0, 30), (80, 120)], [(0, 50), (80, 120)]]
    assert [f.qualifiers for f in rebuilt] == [{"product": "p"}, {"product": "p"}]


def test_editor_blank_join_row_still_attaches_to_the_existing_feature():
    """A qualifier row typed in by hand has no Join value; it must join the feature, as before."""
    feature = Feature("CDS", 0, 120, 1, "Manual", {"gene": "g"}, parts=[(0, 30), (80, 120)])
    rows = features_to_rows([feature])
    rows.append({"Key": "CDS", "Start (1-based)": 1, "End": 120, "Strand": "+", "Source": "Manual",
                 "Join": "", "Provenance": "", "Qualifier": "product", "Value": "added"})
    rebuilt, errors = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert not errors
    assert len(rebuilt) == 1
    assert rebuilt[0].parts == [(0, 30), (80, 120)]
    assert rebuilt[0].qualifiers == {"gene": "g", "product": "added"}


def test_editor_join_is_dropped_when_outer_bounds_are_edited_as_before():
    feature = Feature("CDS", 0, 120, 1, "Manual", {"gene": "g"}, parts=[(0, 30), (80, 120)])
    rows = features_to_rows([feature])
    for row in rows:
        row["End"] = 130
    rebuilt, _ = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert rebuilt[0].parts == []
