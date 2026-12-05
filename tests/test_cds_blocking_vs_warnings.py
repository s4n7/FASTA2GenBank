"""CDS validation: blocking errors versus advisory warnings."""

from __future__ import annotations

import pytest

from fasta2genbank.cds import INTERNAL_STOP_EXCUSES, validate_cds


def _q(**overrides):
    quals = {"codon_start": "1", "transl_table": "1", "partial": "00"}
    quals.update(overrides)
    return quals


def _check(seq, strand=1, parts=None, **quals):
    return validate_cds(seq, 0, len(seq), strand, _q(**quals), parts)


# --------------------------------------------------------------------------- #
# valid is exactly "no blocking errors"
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize(
    "seq,quals",
    [
        ("ATGGCCTAA", {}),
        ("ATGGCCATG" * 10, {}),                      # no terminal stop: advisory only
        ("CCCGCCAAA", {}),                           # no start, no stop: advisory only
        ("ATGTAAGCCTGA", {}),                        # internal stop: BLOCKING
        ("AT", {}),                                  # too short: BLOCKING
        ("ATGGCCTAA", {"partial": "true"}),          # malformed: BLOCKING
    ],
)
def test_valid_is_true_exactly_when_there_are_no_errors(seq, quals):
    result = _check(seq, **quals)
    assert result.valid == (not result.errors)


# --------------------------------------------------------------------------- #
# Internal stop codon: now blocking unless explicitly excused
# --------------------------------------------------------------------------- #
def test_internal_stop_codon_is_a_blocking_error_not_a_warning():
    result = _check("ATGTAAGCCTGA")
    assert not result.valid
    assert result.internal_stop_codon is True
    assert result.first_stop_codon_index == 2
    assert any("Internal stop codon" in e for e in result.errors)
    assert not any("Internal stop codon" in w for w in result.warnings)


@pytest.mark.parametrize("excuse", INTERNAL_STOP_EXCUSES)
def test_internal_stop_is_allowed_with_pseudo_or_a_translation_exception(excuse):
    result = _check("ATGTAAGCCTGA", **{excuse: "true"})
    assert result.valid, result.errors
    assert result.internal_stop_codon is True  # still reported
    assert any("Internal stop codon" in w and excuse in w for w in result.warnings)


def test_terminal_stop_codon_is_not_an_internal_stop():
    result = _check("ATGGCCTAA")
    assert result.valid
    assert not result.internal_stop_codon


# --------------------------------------------------------------------------- #
# Locations: order, overlap, strand
# --------------------------------------------------------------------------- #
def test_minus_strand_parts_listed_in_ascending_order_are_rejected():
    seq = "AAACCCATG"
    ascending = validate_cds(seq, 0, 9, -1, _q(), parts=[(0, 3), (6, 9)])
    descending = validate_cds(seq, 0, 9, -1, _q(), parts=[(6, 9), (0, 3)])
    assert not ascending.valid
    assert any("descending" in e for e in ascending.errors)
    assert descending.valid


def test_plus_strand_parts_listed_in_descending_order_are_rejected():
    result = validate_cds("ATGGCCATGGCC", 0, 12, 1, _q(), parts=[(6, 12), (0, 6)])
    assert not result.valid
    assert any("ascending" in e for e in result.errors)


def test_overlapping_parts_are_rejected_explicitly():
    result = validate_cds("ATGGCCATGGCC", 0, 12, 1, _q(), parts=[(0, 8), (6, 12)])
    assert not result.valid
    assert any("overlap" in e for e in result.errors)


def test_invalid_strand_is_an_error():
    result = validate_cds("ATGGCCTAA", 0, 9, 0, _q())
    assert not result.valid
    assert any("Strand" in e for e in result.errors)


# --------------------------------------------------------------------------- #
# Qualifiers
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("bad", ["true", "5", "x0", "", "500"])
def test_malformed_partial_qualifier_is_a_blocking_error(bad):
    result = _check("ATGGCCTAA", partial=bad)
    if bad == "":
        assert result.valid  # an empty value means "not partial"
    else:
        assert not result.valid
        assert any("Malformed partial" in e for e in result.errors)


@pytest.mark.parametrize("flag", ["00", "50", "03", "53", "55", "05"])
def test_well_formed_partial_values_are_accepted(flag):
    assert not any("Malformed partial" in e for e in _check("ATGGCCATGGCC", partial=flag).errors)


def test_repeated_conflicting_codon_start_is_an_error():
    result = validate_cds("ATGGCCTAA", 0, 9, 1, {"codon_start": ["1", "2"], "transl_table": "1", "partial": "00"})
    assert not result.valid
    assert any("conflicting" in e for e in result.errors)


def test_repeated_identical_values_are_not_a_conflict():
    result = validate_cds("ATGGCCTAA", 0, 9, 1, {"codon_start": ["1", "1"], "transl_table": ["1"], "partial": "00"})
    assert result.valid, result.errors


def test_list_valued_qualifiers_do_not_break_validation():
    result = validate_cds(
        "ATGGCCTAA", 0, 9, 1,
        {"codon_start": ["1"], "transl_table": ["1"], "partial": ["00"], "translation": ["MA*"]},
    )
    assert result.valid
    assert result.translation == "MA*"


def test_cds_shorter_than_one_codon_is_blocking_even_when_flagged_partial():
    result = _check("AT", partial="50")
    assert not result.valid
    assert any("shorter than one codon" in e for e in result.errors)


def test_codon_start_beyond_the_sequence_is_an_error():
    result = validate_cds("AT", 0, 2, 1, _q(codon_start="3"))
    assert not result.valid


# --------------------------------------------------------------------------- #
# Advisory warnings never block
# --------------------------------------------------------------------------- #
def test_missing_stop_codon_warns_but_does_not_block():
    result = _check("ATGGCCGCC")
    assert result.valid
    assert any("stop codon" in w for w in result.warnings)


def test_missing_start_codon_warns_but_does_not_block():
    result = _check("CCCGCCTAA")
    assert result.valid
    assert any("start codon" in w for w in result.warnings)


def test_alternative_start_codon_warning_respects_the_translation_table():
    # GTG is an accepted start in translation table 11 but not in table 1.
    assert not any("start codon" in w for w in _check("GTGGCCTAA", transl_table="11").warnings)
    assert any("start codon" in w for w in _check("GTGGCCTAA", transl_table="1").warnings)


def test_five_prime_partial_cds_is_not_warned_about_its_start_codon():
    assert not any("start codon" in w for w in _check("GCCGCCTAA", partial="50").warnings)


def test_ambiguous_bases_warn_but_do_not_block():
    result = _check("ATGNNNTAA")
    assert result.valid
    assert any("ambiguous" in w for w in result.warnings)


def test_three_prime_partial_flag_on_a_cds_that_ends_in_a_stop_warns():
    result = _check("ATGGCCTAA", partial="03")
    assert result.valid
    assert any("3' partial but ends with a stop" in w for w in result.warnings)


def test_translation_mismatch_remains_a_warning():
    result = validate_cds("ATGGCCTAA", 0, 9, 1, _q(translation="MMMM"))
    assert result.valid
    assert any("translation" in w.lower() for w in result.warnings)


def test_a_clean_cds_has_no_errors_and_no_warnings():
    result = _check("ATGGCCTAA")
    assert result.valid and not result.errors and not result.warnings
    assert result.translation == "MA*"
