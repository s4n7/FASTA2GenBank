"""User-experience guarantees of the Streamlit page (driven through AppTest)."""

from __future__ import annotations

from pathlib import Path
from unittest import mock

import pytest

from fasta2genbank.ncbi import NcbiClient
from fasta2genbank.sequences import parse_reference_record
from synth_data import ThreeExonGene, genbank_text, revcomp, rnd, simple_feature

pytest.importorskip("streamlit.testing.v1")
from streamlit.testing.v1 import AppTest  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GENE = ThreeExonGene()
GOOD = rnd(80, 7) + GENE.genomic + rnd(60, 8)


def _drive(fasta: str, gb_text: str) -> AppTest:
    reference, parsed = parse_reference_record(gb_text)
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90)
    at.session_state["loaded_reference"] = {
        "accession": "REF1.1", "title": "synthetic", "moltype": "DNA",
        "length": reference.length, "sequence": str(reference.seq),
        "features": parsed, "record": reference,
    }
    at.run()
    at.text_area[0].set_value(fasta)
    with mock.patch.object(NcbiClient, "fetch_reference_genbank", return_value=gb_text):
        next(b for b in at.button if b.label == "Generate annotation").click()
        at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at


def _texts_inside_expanders(at: AppTest) -> list:
    found = []

    def walk(node):
        for child in getattr(node, "children", {}).values():
            for attr in ("value", "body"):
                value = getattr(child, attr, None)
                if isinstance(value, str):
                    found.append(value)
            walk(child)

    for expander in at.expander:
        walk(expander)
    return found


def _internal_stop_reference():
    cds = "ATG" + "GCC" * 4 + "TAA" + "GCC" * 4 + "TGA"
    genomic = rnd(100, 31) + cds + rnd(100, 32)
    gb = genbank_text(genomic, [simple_feature(
        "CDS", 100, 100 + len(cds), 1, gene="STP", codon_start="1", transl_table="1", product="p")])
    return genomic, gb


GOOD_GB = genbank_text(GENE.genomic, GENE.plus_features())


# --------------------------------------------------------------------------- #
# Mapping summary
# --------------------------------------------------------------------------- #
def test_summary_table_shows_orientation_identity_coverage_and_status_per_sequence():
    fasta = f">good\n{GOOD}\n>flipped\n{revcomp(GOOD)}\n>unrelated\n{rnd(700, 99)}\n"
    table = _drive(fasta, GOOD_GB).dataframe[0].value
    assert list(table.columns) == [
        "Sequence", "Length (bp)", "Orientation", "Identity", "Query coverage", "Annotations", "Status"]
    rows = {row["Sequence"]: row for _, row in table.iterrows()}
    assert set(rows) == {"good", "flipped", "unrelated"}
    assert rows["good"]["Orientation"] == "forward" and rows["flipped"]["Orientation"] == "reverse"
    assert rows["good"]["Identity"] == "100.0%"
    assert rows["good"]["Status"] == "Annotated" and rows["good"]["Annotations"] == 2
    assert rows["good"]["Length (bp)"] == len(GOOD)
    # an unrelated sequence must not show a fabricated orientation or identity
    assert rows["unrelated"]["Orientation"] == "–" and rows["unrelated"]["Identity"] == "–"
    assert rows["unrelated"]["Status"] == "No annotations transferred"
    assert rows["unrelated"]["Annotations"] == 0


def test_summary_marks_an_ambiguous_mapping_as_withheld():
    unit = rnd(80, 21)
    ref = rnd(100, 22) + unit + rnd(40, 23) + unit + rnd(40, 24) + unit + rnd(100, 25)
    gb = genbank_text(ref, [simple_feature("misc_feature", 100, 180, 1, note="copy 1")])
    table = _drive(f">rep\n{unit}\n", gb).dataframe[0].value
    assert table.iloc[0]["Status"] == "Withheld: ambiguous mapping"
    assert table.iloc[0]["Annotations"] == 0


def test_payload_carries_the_match_summary_and_keeps_its_original_keys():
    at = _drive(f">good\n{GOOD}\n", GOOD_GB)
    payload = at.session_state["result"]["sequences"]["good"]
    assert {"length", "features", "sequence", "match"} <= set(payload)
    assert payload["match"]["status"] == "Annotated"
    assert payload["match"]["orientation"] == "forward"
    assert 0.99 <= payload["match"]["identity"] <= 1.0


def test_summary_reports_transfer_switched_off():
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90)
    reference, parsed = parse_reference_record(GOOD_GB)
    at.session_state["loaded_reference"] = {
        "accession": "REF1.1", "title": "t", "moltype": "DNA", "length": reference.length,
        "sequence": str(reference.seq), "features": parsed, "record": reference}
    at.run()
    at.text_area[0].set_value(f">q\n{GOOD}")
    next(t for t in at.toggle if t.label == "Transfer reference annotations").set_value(False)
    with mock.patch.object(NcbiClient, "fetch_reference_genbank", return_value=GOOD_GB):
        next(b for b in at.button if b.label == "Generate annotation").click()
        at.run()
    assert at.dataframe[0].value.iloc[0]["Status"] == "Transfer switched off"


# --------------------------------------------------------------------------- #
# Export readiness is visible without opening anything
# --------------------------------------------------------------------------- #
def test_ready_banner_is_shown_when_everything_validates():
    at = _drive(f">good\n{GOOD}\n", GOOD_GB)
    assert [s.value for s in at.success] == ["1 of 1 sequence(s) passed validation and can be exported below."]
    assert not at.error


def test_blocking_reason_is_visible_outside_every_collapsed_section():
    genomic, gb = _internal_stop_reference()
    at = _drive(f">Q1\n{rnd(40, 1)}{genomic}{rnd(40, 2)}\n", gb)
    hidden = _texts_inside_expanders(at)
    banner = [e.value for e in at.error if "cannot be exported yet" in e.value]
    assert len(banner) == 1
    assert banner[0] not in hidden  # i.e. it sits in the open page, not inside an expander
    assert "Nothing can be exported" in banner[0]
    assert "**Q1**" in banner[0] and "Internal stop codon" in banner[0]
    assert "Review & edit feature tables" in banner[0]


def test_banner_distinguishes_blocked_from_exportable_sequences():
    genomic, gb = _internal_stop_reference()
    fasta = f">bad\n{rnd(40, 1)}{genomic}{rnd(40, 2)}\n>unrelated\n{rnd(300, 5)}\n"
    at = _drive(fasta, gb)
    banner = next(e.value for e in at.error if "cannot be exported yet" in e.value)
    assert banner.startswith("1 of 2 sequence(s) cannot be exported yet.")
    assert "The other 1 sequence(s) are exported below." in banner
    assert "**bad**" in banner and "**unrelated**" not in banner
    exported = "\n".join(block.value for block in at.code)
    assert ">Feature unrelated" in exported and ">Feature bad" not in exported


def test_a_long_problem_list_is_summarised_not_dumped():
    genomic, gb = _internal_stop_reference()
    at = _drive(f">Q1\n{rnd(40, 1)}{genomic}{rnd(40, 2)}\n", gb)
    banner = next(e.value for e in at.error if "cannot be exported yet" in e.value)
    assert banner.count("\n- ") == 1  # one bullet per blocked sequence


# --------------------------------------------------------------------------- #
# Messages and copy
# --------------------------------------------------------------------------- #
def test_below_threshold_message_states_the_numbers_and_the_requirement():
    query = rnd(800, 11) + GENE.genomic + rnd(800, 12)  # about 27% aligned
    at = _drive(f">low\n{query}\n", GOOD_GB)
    message = next(w.value for w in at.warning if "below annotation-transfer thresholds" in w.value)
    assert "query coverage" in message and "needs at least 50%" in message
    assert "%" in message.split("query coverage")[1][:12]  # an actual measured value


def test_no_alignment_message_says_the_sequence_does_not_align():
    at = _drive(f">x\n{rnd(700, 99)}\n", GOOD_GB)
    assert any("does not align to the reference" in w.value for w in at.warning)


def test_page_copy_does_not_claim_submission_readiness_or_experimental_verification():
    at = _drive(f">good\n{GOOD}\n", GOOD_GB)
    markdown = " ".join(m.value for m in at.markdown).lower()
    captions = " ".join(c.value for c in at.caption).lower()
    assert "submission-ready" not in markdown + captions
    assert "not experimental verification" in captions
    assert "table2asn" in captions
