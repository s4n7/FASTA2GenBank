"""Repeated qualifier values (several /db_xref, /EC_number, /note ...) must survive."""

from __future__ import annotations

from io import StringIO

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from fasta2genbank.editor import EDITOR_COLUMNS, features_to_rows, rows_to_features
from fasta2genbank.export import build_table_text
from fasta2genbank.features import (
    Feature,
    add_qualifier_value,
    clean_qualifiers,
    first_qualifier,
    iter_qualifier_items,
    qualifier_values,
    validate_table,
)
from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.sequences import Sequence, parse_reference_record
from fasta2genbank.transfer import _sanitize_for_submission, transfer_annotations
from synth_data import genbank_text, orf, rnd, simple_feature


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def test_qualifier_values_normalises_every_shape():
    assert qualifier_values(None) == []
    assert qualifier_values("a") == ["a"]
    assert qualifier_values(["a", "b"]) == ["a", "b"]
    assert qualifier_values(("a", None, "b")) == ["a", "b"]
    assert qualifier_values([]) == []
    assert qualifier_values(5) == ["5"]


def test_first_qualifier_and_iteration_order():
    quals = {"b": ["2", "3"], "a": "1", "empty": []}
    assert first_qualifier(quals, "b") == "2"
    assert first_qualifier(quals, "missing", "dflt") == "dflt"
    assert first_qualifier(quals, "empty", "dflt") == "dflt"
    assert list(iter_qualifier_items(quals)) == [("a", "1"), ("b", "2"), ("b", "3")]


def test_add_qualifier_value_builds_a_list_only_when_repeated():
    quals = {}
    add_qualifier_value(quals, "db_xref", "A:1")
    assert quals == {"db_xref": "A:1"}
    add_qualifier_value(quals, "db_xref", "B:2")
    add_qualifier_value(quals, "db_xref", "C:3")
    assert quals == {"db_xref": ["A:1", "B:2", "C:3"]}


def test_clean_qualifiers_default_is_unchanged_and_preserve_is_opt_in():
    raw = {"db_xref": ["taxon:562", "GeneID:1"], "note": "a\nb\t", "gene": ["x"]}
    assert clean_qualifiers(raw, "source") == {"db_xref": "taxon:562", "note": "a b", "gene": "x"}
    kept = clean_qualifiers(raw, "source", preserve_repeats=True)
    assert kept == {"db_xref": ["taxon:562", "GeneID:1"], "note": "a b", "gene": "x"}


# --------------------------------------------------------------------------- #
# Parse -> transfer
# --------------------------------------------------------------------------- #
def _reference_with_repeats():
    cds_seq = orf(60, 5)
    seq = rnd(100, 1) + cds_seq + rnd(100, 2)
    gb = genbank_text(seq, [
        simple_feature("CDS", 100, 100 + len(cds_seq), 1,
                       gene="TST", product="p", codon_start="1", transl_table="1",
                       db_xref=["GeneID:1", "UniProtKB:P1", "CCDS:CCDS1.1"],
                       EC_number=["1.1.1.1", "2.2.2.2"],
                       inference=["similar to DNA sequence:A", "similar to RNA sequence:B"]),
    ])
    return seq, parse_reference_record(gb)


def test_reference_parser_keeps_every_value():
    _, (_, parsed) = _reference_with_repeats()
    cds = next(p for p in parsed if p["key"] == "CDS")
    assert cds["qualifiers"]["db_xref"] == ["GeneID:1", "UniProtKB:P1", "CCDS:CCDS1.1"]
    assert cds["qualifiers"]["EC_number"] == ["1.1.1.1", "2.2.2.2"]


def test_transfer_preserves_repeated_values_and_sanitises_each_one():
    seq, (reference, parsed) = _reference_with_repeats()
    query = rnd(60, 3) + seq + rnd(60, 4)
    match = match_query_to_reference(query, seq, "REF1.1", len(seq))
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match, selected_features=["CDS"])
    cds = next(f for f in out if f.key == "CDS")
    # CCDS cross-references are dropped by submission cleaning, the others stay
    assert cds.qualifiers["db_xref"] == ["GeneID:1", "UniProtKB:P1"]
    assert cds.qualifiers["EC_number"] == ["1.1.1.1", "2.2.2.2"]
    assert cds.qualifiers["inference"] == ["similar to DNA sequence:A", "similar to RNA sequence:B"]


def test_without_submission_cleaning_all_values_are_kept():
    seq, (reference, parsed) = _reference_with_repeats()
    query = rnd(60, 3) + seq + rnd(60, 4)
    match = match_query_to_reference(query, seq, "REF1.1", len(seq))
    out = transfer_annotations(parsed, reference, Sequence("Q", Seq(query)), match,
                               selected_features=["CDS"], submission_clean=False)
    cds = next(f for f in out if f.key == "CDS")
    assert cds.qualifiers["db_xref"] == ["GeneID:1", "UniProtKB:P1", "CCDS:CCDS1.1"]


def test_sanitise_drops_a_lone_ccds_xref_entirely_and_keeps_single_values_scalar():
    assert "db_xref" not in _sanitize_for_submission({"db_xref": "CCDS:1"}, "CDS")
    assert _sanitize_for_submission({"db_xref": ["CCDS:1", "GeneID:2"]}, "CDS")["db_xref"] == "GeneID:2"
    assert _sanitize_for_submission({"db_xref": "GeneID:2"}, "CDS")["db_xref"] == "GeneID:2"


# --------------------------------------------------------------------------- #
# Export
# --------------------------------------------------------------------------- #
def test_table_export_writes_one_line_per_value():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "g", "db_xref": ["A:1", "B:2"], "note": ["n1", "n2", "n3"]})
    table = build_table_text("S", [feature])
    assert table.count("\t\t\tdb_xref\t") == 2
    assert "\t\t\tdb_xref\tA:1\n\t\t\tdb_xref\tB:2" in table
    assert [line for line in table.splitlines() if "\tnote\t" in line] == [
        "\t\t\tnote\tn1", "\t\t\tnote\tn2", "\t\t\tnote\tn3",
    ]
    assert "['" not in table  # the list's repr must never leak


def test_single_valued_table_output_is_byte_identical_to_before():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "g", "product": "p", "codon_start": "1"})
    assert build_table_text("S", [feature]) == (
        ">Feature S\n1\t30\tCDS\n\t\t\tcodon_start\t1\n\t\t\tgene\tg\n\t\t\tproduct\tp"
    )


# --------------------------------------------------------------------------- #
# GenBank
# --------------------------------------------------------------------------- #
def test_genbank_record_round_trips_repeated_values():
    seq = rnd(90, 7)
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "g", "db_xref": ["A:1", "B:2"], "EC_number": ["1.1.1.1", "2.2.2.2"]})
    text = build_genbank_record("S", seq, [feature])
    assert '/db_xref="A:1"' in text and '/db_xref="B:2"' in text
    assert "['" not in text
    ok, errors, _ = validate_genbank_record(text)
    assert ok, errors
    record = SeqIO.read(StringIO(text), "genbank")
    cds = next(f for f in record.features if f.type == "CDS")
    assert cds.qualifiers["db_xref"] == ["A:1", "B:2"]
    assert cds.qualifiers["EC_number"] == ["1.1.1.1", "2.2.2.2"]


def test_genbank_skips_empty_values_but_keeps_the_rest():
    text = build_genbank_record("S", rnd(60, 8), [Feature("CDS", 0, 30, 1, "Manual", {"db_xref": ["", "A:1"], "gene": ""})])
    assert text.count("/db_xref") == 1
    assert "/gene" not in text


# --------------------------------------------------------------------------- #
# Editor
# --------------------------------------------------------------------------- #
def test_editor_expands_repeats_into_rows_and_reassembles_them_in_order():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "g", "db_xref": ["A:1", "B:2", "C:3"]})
    rows = features_to_rows([feature])
    assert [r["Value"] for r in rows if r["Qualifier"] == "db_xref"] == ["A:1", "B:2", "C:3"]
    rebuilt, errors = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert not errors
    assert rebuilt[0].qualifiers == feature.qualifiers


def test_user_added_row_with_an_existing_qualifier_name_adds_a_value_instead_of_overwriting():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "x", "db_xref": "A:1"})
    rows = features_to_rows([feature])
    rows.append({**rows[0], "Qualifier": "db_xref", "Value": "B:2"})
    rebuilt, _ = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert rebuilt[0].qualifiers["db_xref"] == ["A:1", "B:2"]


def test_identical_repeat_of_a_once_only_qualifier_is_dropped_by_the_editor():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "x"})
    rows = features_to_rows([feature])
    rows.append({**rows[0], "Qualifier": "gene", "Value": "x"})
    rebuilt, _ = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert rebuilt[0].qualifiers["gene"] == "x"


def test_differing_repeat_of_a_once_only_qualifier_is_kept_and_reported_not_lost():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"gene": "x"})
    rows = features_to_rows([feature])
    rows.append({**rows[0], "Qualifier": "gene", "Value": "y"})
    rebuilt, _ = rows_to_features(pd.DataFrame(rows, columns=EDITOR_COLUMNS), "S")
    assert rebuilt[0].qualifiers["gene"] == ["x", "y"]
    errors = validate_table(rebuilt, "S", sequence_length=100)
    assert any("/gene may appear only once" in e for e in errors)


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #
def test_repeatable_qualifiers_with_different_values_are_valid():
    feature = Feature("CDS", 0, 30, 1, "Manual", {"db_xref": ["A:1", "B:2"], "note": ["x", "y"]})
    assert feature.is_valid() == []


def test_features_differing_only_in_repeated_values_are_not_duplicates():
    a = Feature("gene", 0, 30, 1, "Manual", {"db_xref": ["A:1", "B:2"]})
    b = Feature("gene", 0, 30, 1, "Manual", {"db_xref": ["A:1", "C:3"]})
    assert not any("Duplicate" in e for e in validate_table([a, b], "S", sequence_length=100))


def test_identical_features_with_identical_repeats_are_still_duplicates():
    a = Feature("gene", 0, 30, 1, "Manual", {"db_xref": ["A:1", "B:2"]})
    b = Feature("gene", 0, 30, 1, "Manual", {"db_xref": ["A:1", "B:2"]})
    assert any("Duplicate" in e for e in validate_table([a, b], "S", sequence_length=100))
