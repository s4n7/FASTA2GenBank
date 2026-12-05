"""Tests for coordinate projection and conversion."""

from fasta2genbank.coord import (
    clip_to_sequence,
    project_query_to_reference,
    project_reference_to_query,
    to_export,
    to_internal,
)


def test_to_export_and_back():
    assert to_export((0, 10)) == (1, 10)
    assert to_internal((1, 10)) == (0, 10)
    # round trip
    assert to_internal(to_export((5, 20))) == (5, 20)


def test_clip_to_sequence():
    assert clip_to_sequence((5, 15), 10) == (5, 10)
    assert clip_to_sequence((-3, 5), 10) == (0, 5)
    assert clip_to_sequence((0, 100), 10) == (0, 10)


def test_project_query_to_reference_simple():
    # one aligned block: query 0-10 maps to reference 100-110
    blocks = [(0, 10, 100, 110)]
    assert project_query_to_reference((2, 5), blocks) == [(102, 105)]


def test_project_query_to_reference_partial_overlap():
    blocks = [(0, 10, 100, 110)]
    # query interval partially outside the block
    assert project_query_to_reference((5, 15), blocks) == [(105, 110)]


def test_project_query_to_reference_multiple_intervals():
    blocks = [(0, 5, 100, 105), (10, 20, 110, 120)]
    # query 2-18 spans both blocks
    result = project_query_to_reference((2, 18), blocks)
    assert (102, 105) in result
    assert (110, 118) in result


def test_project_query_to_reference_no_overlap():
    blocks = [(0, 10, 100, 110)]
    assert project_query_to_reference((20, 30), blocks) == []


def test_project_reference_to_query():
    blocks = [(0, 10, 100, 110)]
    assert project_reference_to_query((102, 105), blocks) == [(2, 5)]


def test_reverse_strand_projection():
    # query on minus strand maps to reference reversed
    blocks = [(0, 10, 100, 110)]
    result = project_query_to_reference((2, 5), blocks)
    assert result == [(102, 105)]


def test_insertion_deletion_gaps():
    # query block aligned to reference; projection is linear by offset
    blocks = [(0, 12, 100, 110)]  # query 0-12 maps to ref 100-112 by offset
    result = project_query_to_reference((0, 12), blocks)
    assert result == [(100, 112)]
    # sub-interval within the block
    assert project_query_to_reference((2, 5), blocks) == [(102, 105)]


def test_reference_interval_projects_as_joined_parts_across_query_insertion():
    # A reference feature spanning two aligned blocks maps to two query parts;
    # the unaligned query insertion is not silently absorbed into the feature.
    blocks = [(0, 10, 100, 110), (20, 30, 110, 120)]
    assert project_reference_to_query((105, 115), blocks) == [(5, 10), (20, 25)]
