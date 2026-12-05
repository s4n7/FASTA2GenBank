"""Tests for the feature model and validation."""

from fasta2genbank.features import (
    FEATURE_TYPES,
    TRANSFER_FEATURE_TYPES,
    Feature,
    SOURCE_STATES,
    clean_qualifiers,
    validate_table,
)


def test_feature_valid():
    f = Feature(key="gene", start=0, end=10, strand=1, source="Manual")
    assert f.is_valid() == []


def test_feature_invalid_key():
    f = Feature(key="bogus", start=0, end=10)
    assert "Unknown feature key" in f.is_valid()[0]


def test_feature_end_not_greater_than_start():
    f = Feature(key="gene", start=10, end=5)
    errs = f.is_valid()
    assert any("greater than start" in e for e in errs)


def test_feature_invalid_strand():
    f = Feature(key="gene", start=0, end=10, strand=0)
    errs = f.is_valid()
    assert any("Strand" in e for e in errs)


def test_feature_invalid_source():
    f = Feature(key="gene", start=0, end=10, source="Unknown")
    errs = f.is_valid()
    assert any("Invalid source state" in e for e in errs)


def test_pseudogene_requires_pseudo_qualifier():
    f = Feature(key="pseudogene", start=0, end=10, source="Manual")
    errs = f.is_valid()
    assert any("pseudo" in e for e in errs)

    f2 = Feature(
        key="pseudogene", start=0, end=10, source="Manual", qualifiers={"pseudo": "true"}
    )
    assert f2.is_valid() == []


def test_validate_table_empty():
    assert validate_table([], "SEQ1") == ["No features to validate."]


def test_validate_table_duplicate():
    feats = [
        Feature(key="gene", start=0, end=10, strand=1),
        Feature(key="gene", start=0, end=10, strand=1),
    ]
    errs = validate_table(feats, "SEQ1")
    assert any("Duplicate" in e for e in errs)


def test_feature_types_contains_expected():
    for key in ["gene", "CDS", "exon", "intron", "mRNA", "5'UTR", "3'UTR",
                "tRNA", "rRNA", "ncRNA", "regulatory", "variation", "pseudogene"]:
        assert key in FEATURE_TYPES


def test_all_supported_feature_types_remain_transferable():
    assert TRANSFER_FEATURE_TYPES == set(FEATURE_TYPES) - {"source"}
    assert "misc_feature" in TRANSFER_FEATURE_TYPES
    assert "repeat_region" in TRANSFER_FEATURE_TYPES


def test_clean_qualifiers_flattens_lists_and_control_characters():
    cleaned = clean_qualifiers(
        {"db_xref": ["taxon:562", "GeneID:1"], "note": "line one\nline two\t"},
        "source",
    )
    assert cleaned == {"db_xref": "taxon:562", "note": "line one line two"}


def test_projected_cds_drops_reference_translation():
    qualifiers = {"gene": "lacZ", "translation": "MKV", "protein_id": "NP_1.1"}
    assert clean_qualifiers(qualifiers, "CDS", projected=True) == {
        "gene": "lacZ",
        "protein_id": "NP_1.1",
    }
    assert clean_qualifiers(qualifiers, "CDS")["translation"] == "MKV"


def test_source_states():
    assert SOURCE_STATES == ["Transferred", "Predicted", "Manual"]


def test_source_is_a_supported_feature():
    feature = Feature(
        key="source",
        start=0,
        end=10,
        source="Transferred",
        qualifiers={"organism": "Escherichia coli", "mol_type": "genomic DNA"},
    )
    assert feature.is_valid() == []


def test_joined_feature_validates_each_part():
    feature = Feature(
        key="CDS",
        start=0,
        end=30,
        source="Manual",
        parts=[(0, 10), (20, 30)],
    )
    assert feature.is_valid() == []
    assert feature.intervals() == [(0, 10), (20, 30)]

    broken = Feature(
        key="CDS",
        start=0,
        end=30,
        source="Manual",
        parts=[(0, 10), (20, 20)],
    )
    assert any("part" in error.lower() for error in broken.is_valid())


def test_filter_transfer_features_utr_switch_selects_both_utr_keys():
    from fasta2genbank.features import filter_transfer_features

    features = [
        {"key": "source"},
        {"key": "gene"},
        {"key": "5'UTR"},
        {"key": "3'UTR"},
        {"key": "CDS"},
        {"key": "exon"},
    ]
    selected = filter_transfer_features(features, ["UTR", "CDS"])
    assert [item["key"] for item in selected] == ["source", "5'UTR", "3'UTR", "CDS"]


def test_filter_transfer_features_only_keeps_selected_and_source():
    from fasta2genbank.features import filter_transfer_features

    features = [{"key": key} for key in ["source", "gene", "CDS", "exon", "intron", "mRNA"]]
    selected = filter_transfer_features(features, ["gene", "intron"])
    assert [item["key"] for item in selected] == ["source", "gene", "intron"]


def test_filter_transfer_features_can_select_other_supported_feature_classes():
    from fasta2genbank.features import filter_transfer_features

    features = [
        {"key": "source"}, {"key": "gene"}, {"key": "misc_feature"},
        {"key": "repeat_region"}, {"key": "regulatory"}, {"key": "CDS"},
    ]
    selected = filter_transfer_features(features, ["misc_feature", "repeat_region"])
    assert [item["key"] for item in selected] == ["source", "misc_feature", "repeat_region"]
