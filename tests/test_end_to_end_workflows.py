"""Representative FASTA -> annotated GenBank / feature-table workflows.

Part 1 drives the library exactly as ``app.py`` does (parse, match, transfer,
editor round trip, validation, export).  Part 2 drives the real Streamlit page
through ``streamlit.testing.v1.AppTest`` with the NCBI download mocked.
"""

from __future__ import annotations

from io import StringIO
from pathlib import Path
from unittest import mock

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from fasta2genbank.cds import validate_cds
from fasta2genbank.editor import EDITOR_COLUMNS, features_to_rows, rows_to_features
from fasta2genbank.export import build_table_text
from fasta2genbank.features import validate_table
from fasta2genbank.genbank import build_genbank_record, validate_genbank_record
from fasta2genbank.matching import match_query_to_reference
from fasta2genbank.ncbi import NcbiClient
from fasta2genbank.sequences import parse_fasta, parse_reference_record
from fasta2genbank.transfer import transfer_annotations
from synth_data import (
    ThreeExonGene, genbank_text, orf, revcomp, rnd, simple_feature,
)

ROOT = Path(__file__).resolve().parents[1]
GENE = ThreeExonGene()
LEFT, RIGHT = rnd(120, 7), rnd(90, 8)
DEFAULT_SELECTION = ["UTR", "CDS", "exon", "intron", "gene"]


def _reference_text(genomic=None, feats=None):
    genomic = genomic or GENE.genomic
    feats = feats or GENE.plus_features(db_xref=["GeneID:1", "UniProtKB:P1"], EC_number=["1.1.1.1", "2.2.2.2"])
    return genbank_text(genomic, feats)


def run_pipeline(fasta_text, gb_text, selected=DEFAULT_SELECTION, edit=True):
    """Mirror app.run_annotation + the review step; return per-sequence artefacts."""
    reference, parsed = parse_reference_record(gb_text)
    results = {}
    for subject in parse_fasta(fasta_text):
        match = match_query_to_reference(str(subject.seq), str(reference.seq), reference.identifier, reference.length)
        notes = []
        features = transfer_annotations(parsed, reference, subject, match,
                                        selected_features=selected, diagnostics=notes)
        if edit:  # the data-editor round trip the app performs
            frame = pd.DataFrame(features_to_rows(features), columns=EDITOR_COLUMNS)
            features, row_errors = rows_to_features(frame, subject.identifier)
            assert not row_errors
        seq = str(subject.seq).upper()
        table_errors = validate_table(features, subject.identifier, sequence_length=subject.length)
        cds_results = [
            validate_cds(seq, f.start, f.end, f.strand, f.qualifiers, f.parts)
            for f in features if f.key == "CDS"
        ]
        results[subject.identifier] = {
            "match": match, "features": features, "notes": notes, "seq": seq,
            "table_errors": table_errors, "cds": cds_results,
            "genbank": build_genbank_record(subject.identifier, seq, features),
            "table": build_table_text(subject.identifier, features),
        }
    return results


# --------------------------------------------------------------------------- #
# Part 1: library workflows
# --------------------------------------------------------------------------- #
def test_forward_gene_with_flanks_to_valid_genbank():
    query = LEFT + GENE.genomic + RIGHT
    out = run_pipeline(f">Q1 forward\n{query}\n", _reference_text())["Q1"]
    assert out["table_errors"] == []
    assert all(c.valid and not c.warnings for c in out["cds"])
    ok, errors, _ = validate_genbank_record(out["genbank"])
    assert ok, errors
    record = SeqIO.read(StringIO(out["genbank"]), "genbank")
    assert str(record.seq) == query
    cds = next(f for f in record.features if f.type == "CDS")
    assert cds.qualifiers["db_xref"] == ["GeneID:1", "UniProtKB:P1"]
    assert cds.qualifiers["EC_number"] == ["1.1.1.1", "2.2.2.2"]
    assert len(cds.location.parts) == 3
    assert str(cds.extract(record.seq).translate()) == str(Seq(GENE.cds).translate())


def test_reverse_complement_query_produces_minus_strand_annotation_on_the_original_sequence():
    forward = LEFT + GENE.genomic + RIGHT
    query = revcomp(forward)
    out = run_pipeline(f">Qrev\n{query}\n", _reference_text())["Qrev"]
    assert out["match"].orientation == "reverse"
    record = SeqIO.read(StringIO(out["genbank"]), "genbank")
    assert str(record.seq) == query  # stored as submitted, not reverse-complemented
    cds = next(f for f in record.features if f.type == "CDS")
    assert cds.location.strand == -1
    assert str(cds.extract(record.seq).translate()) == str(Seq(GENE.cds).translate())
    assert "complement(join(" in out["genbank"]


def test_minus_strand_reference_gene_round_trips_through_the_editor_and_both_exports():
    genomic = GENE.minus_genomic()
    gb = _reference_text(genomic, GENE.minus_features(db_xref=["GeneID:2", "UniProtKB:P2"]))
    query = LEFT + genomic + RIGHT
    out = run_pipeline(f">Qminus\n{query}\n", gb)["Qminus"]
    assert out["table_errors"] == [] and all(c.valid for c in out["cds"])
    cds = next(f for f in out["features"] if f.key == "CDS")
    assert cds.strand == -1 and cds.parts == sorted(cds.parts, reverse=True)
    assert out["table"].count("\t\t\tdb_xref\t") == 2
    record = SeqIO.read(StringIO(out["genbank"]), "genbank")
    back = next(f for f in record.features if f.type == "CDS")
    assert [(int(p.start), int(p.end)) for p in back.location.parts] == cds.parts


def test_multi_record_fasta_each_record_handled_independently():
    good = LEFT + GENE.genomic + RIGHT
    unrelated = rnd(700, 99)
    fasta = f">good\n{good}\n>flipped\n{revcomp(good)}\n>unrelated\n{unrelated}\n"
    out = run_pipeline(fasta, _reference_text())
    assert [f.key for f in out["unrelated"]["features"]] == ["source"]
    assert any(n.startswith("No annotations were transferred") for n in out["unrelated"]["notes"])
    for name in ("good", "flipped"):
        assert any(f.key == "CDS" for f in out[name]["features"])
    # every record keeps its complete sequence
    for name, text in (("good", good), ("flipped", revcomp(good)), ("unrelated", unrelated)):
        assert str(SeqIO.read(StringIO(out[name]["genbank"]), "genbank").seq) == text


def test_feature_selection_controls_what_is_transferred():
    query = LEFT + GENE.genomic + RIGHT
    only_gene = run_pipeline(f">Q\n{query}\n", _reference_text(), selected=["gene"])["Q"]["features"]
    assert {f.key for f in only_gene} == {"source", "gene"}
    only_cds = run_pipeline(f">Q\n{query}\n", _reference_text(), selected=["CDS"])["Q"]["features"]
    assert {f.key for f in only_cds} == {"source", "CDS"}
    nothing = run_pipeline(f">Q\n{query}\n", _reference_text(), selected=[])["Q"]["features"]
    assert [f.key for f in nothing] == ["source"]


def test_editor_round_trip_is_lossless_for_a_full_transfer():
    query = LEFT + GENE.genomic + RIGHT
    raw = run_pipeline(f">Q\n{query}\n", _reference_text(), edit=False)["Q"]["features"]
    edited = run_pipeline(f">Q\n{query}\n", _reference_text(), edit=True)["Q"]["features"]
    assert [(f.key, f.start, f.end, f.strand, f.parts, f.qualifiers) for f in raw] == \
           [(f.key, f.start, f.end, f.strand, f.parts, f.qualifiers) for f in edited]


def test_workflow_is_deterministic():
    query = LEFT + GENE.genomic + RIGHT
    a = run_pipeline(f">Q\n{query}\n", _reference_text())["Q"]
    b = run_pipeline(f">Q\n{query}\n", _reference_text())["Q"]
    assert a["table"] == b["table"]
    assert a["genbank"].split("ORIGIN")[1] == b["genbank"].split("ORIGIN")[1]


# --------------------------------------------------------------------------- #
# Part 2: the real Streamlit page
# --------------------------------------------------------------------------- #
def _drive_app(query, gb_text, *, features_off=(), output="table2asn feature table", transfer=True):
    AppTest = pytest.importorskip("streamlit.testing.v1").AppTest  # only the UI tests need Streamlit
    reference, parsed = parse_reference_record(gb_text)
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90)
    at.session_state["loaded_reference"] = {
        "accession": "REF1.1", "title": "synthetic", "moltype": "DNA",
        "length": reference.length, "sequence": str(reference.seq),
        "features": parsed, "record": reference,
    }
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    at.text_area[0].set_value(f">Q1\n{query}")
    for key in features_off:
        next(t for t in at.toggle if t.key == f"feature_transfer_{key}").set_value(False)
    next(s for s in at.selectbox if s.label == "Output format").set_value(output)
    if not transfer:
        next(t for t in at.toggle if t.label == "Transfer reference annotations").set_value(False)
    with mock.patch.object(NcbiClient, "fetch_reference_genbank", return_value=gb_text):
        next(b for b in at.button if b.label == "Generate annotation").click()
        at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at


def _shown_text(at):
    return "\n".join(block.value for block in at.code)


def test_ui_table_output_with_unaligned_flanks_and_repeated_qualifiers():
    query = LEFT + GENE.genomic + RIGHT
    at = _drive_app(query, _reference_text())
    text = _shown_text(at)
    assert text.startswith(">Feature Q1")
    assert f"1\t{len(query)}\tsource" in text
    assert text.count("\t\t\tdb_xref\t") == 2 and text.count("\t\t\tEC_number\t") == 2
    assert not at.error
    assert not at.warning


def test_ui_genbank_output_contains_the_complete_sequence():
    query = LEFT + GENE.genomic + RIGHT
    at = _drive_app(query, _reference_text(), output="GenBank flat file")
    text = _shown_text(at)
    assert "LOCUS" in text and '/db_xref="GeneID:1"' in text and '/db_xref="UniProtKB:P1"' in text
    record = SeqIO.read(StringIO(text), "genbank")
    assert str(record.seq) == query


def test_ui_feature_toggle_still_controls_transfer():
    query = LEFT + GENE.genomic + RIGHT
    text = _shown_text(_drive_app(query, _reference_text(), features_off=["CDS"]))
    assert "\tgene\n" in text and "\tCDS" not in text


def test_ui_transfer_switch_off_gives_a_source_only_record_with_the_full_sequence():
    query = LEFT + GENE.genomic + RIGHT
    text = _shown_text(_drive_app(query, _reference_text(), transfer=False))
    assert f"1\t{len(query)}\tsource" in text
    assert "\tgene" not in text and "\tCDS" not in text


def test_ui_reports_an_ambiguous_mapping_instead_of_transferring_silently():
    unit = rnd(80, 21)
    ref = rnd(100, 22) + unit + rnd(40, 23) + unit + rnd(40, 24) + unit + rnd(100, 25)
    gb = genbank_text(ref, [simple_feature("misc_feature", 100, 180, 1, note="copy 1")])
    at = _drive_app(unit, gb)
    warnings = [w.value for w in at.warning]
    assert any("Ambiguous or repetitive mapping" in w for w in warnings), warnings
    text = _shown_text(at)
    assert "misc_feature" not in text
    assert f"1\t{len(unit)}\tsource" in text


def test_ui_reports_an_unusable_match_instead_of_silently_returning_source_only():
    gb = _reference_text()
    at = _drive_app(rnd(900, 5), gb)
    assert any("No annotations were transferred" in w.value for w in at.warning), [w.value for w in at.warning]


def _internal_stop_reference(extra_qualifiers=None):
    cds = "ATG" + "GCC" * 4 + "TAA" + "GCC" * 4 + "TGA"  # TAA in frame, then more codons
    genomic = rnd(100, 31) + cds + rnd(100, 32)
    quals = {"gene": "STP", "codon_start": "1", "transl_table": "1", "product": "stop-containing"}
    quals.update(extra_qualifiers or {})
    return genomic, genbank_text(genomic, [simple_feature("CDS", 100, 100 + len(cds), 1, **quals)])


def test_ui_blocking_cds_error_stops_export_and_says_why():
    genomic, gb = _internal_stop_reference()
    at = _drive_app(rnd(40, 1) + genomic + rnd(40, 2), gb)
    errors = [e.value for e in at.error]
    assert any("blocking CDS error" in e for e in errors), errors
    assert any("Internal stop codon" in e for e in errors)
    assert not any(block.value.startswith(">Feature") for block in at.code)  # nothing exported


def test_ui_internal_stop_with_pseudo_is_only_a_warning_and_export_proceeds():
    genomic, gb = _internal_stop_reference({"pseudo": ""})
    at = _drive_app(rnd(40, 1) + genomic + rnd(40, 2), gb)
    assert not any("blocking CDS error" in e.value for e in at.error)
    assert any("Internal stop codon" in w.value and "pseudo" in w.value for w in at.warning)
    assert any(block.value.startswith(">Feature") for block in at.code)
