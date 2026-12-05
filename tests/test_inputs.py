"""Tests for uploaded and pasted sequence input handling."""

import pytest

from fasta2genbank.inputs import MAX_UPLOAD_BYTES, prepare_sequence_input


def test_no_upload_returns_pasted_text():
    assert prepare_sequence_input(pasted_text=">sample\nACGT") == ">sample\nACGT"


def test_upload_decodes_utf8_and_bom():
    content = b"\xef\xbb\xbf>sample\r\nACGT\r\n"
    assert prepare_sequence_input("", "sample.FASTA", content) == ">sample\r\nACGT\r\n"


def test_rejects_pasted_text_and_upload_together():
    with pytest.raises(ValueError, match="either"):
        prepare_sequence_input("ACGT", "sample.fa", b">sample\nACGT")


def test_rejects_unsupported_file_type():
    with pytest.raises(ValueError, match="Unsupported file type"):
        prepare_sequence_input("", "sample.csv", b"ACGT")


def test_rejects_empty_upload():
    with pytest.raises(ValueError, match="empty"):
        prepare_sequence_input("", "sample.fa", b"")


def test_rejects_upload_over_size_limit():
    with pytest.raises(ValueError, match="10 MB"):
        prepare_sequence_input("", "sample.fa", b"A" * (MAX_UPLOAD_BYTES + 1))


def test_rejects_non_utf8_upload():
    with pytest.raises(ValueError, match="UTF-8"):
        prepare_sequence_input("", "sample.fa", b"\xff\xfe\x00")


def test_rejects_missing_uploaded_file_bytes():
    with pytest.raises(ValueError, match="could not be read"):
        prepare_sequence_input("", "sample.fa", None)


def test_rejects_pasted_sequence_over_application_limit():
    with pytest.raises(ValueError, match="10 MB"):
        prepare_sequence_input(pasted_text="A" * (MAX_UPLOAD_BYTES + 1))
