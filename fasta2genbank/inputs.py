"""Validation and decoding for uploaded FASTA sequence files."""

from __future__ import annotations

from typing import Optional

# Conservative application-level cap. Streamlit buffers uploads in memory and
# the parser materialises records, so retain a 10 MB ceiling until a production
# deployment passes end-to-end load tests at larger sizes.
MAX_UPLOAD_BYTES = 10 * 1024 * 1024
FASTA_EXTENSIONS = {".fa", ".fasta", ".fna", ".ffn", ".fas", ".txt"}


def prepare_sequence_input(
    pasted_text: str = "",
    upload_name: Optional[str] = None,
    upload_bytes: Optional[bytes] = None,
) -> str:
    """Return the user's DNA text, validating upload type, size and encoding.

    A user may paste sequence text or upload a file, but not submit both at
    once. Parsing and nucleotide validation are performed by ``parse_fasta``.
    """
    pasted_text = pasted_text or ""
    has_pasted_text = bool(pasted_text.strip())
    has_upload = upload_name is not None or upload_bytes is not None

    if has_pasted_text and has_upload:
        raise ValueError("Choose either an uploaded FASTA file or pasted sequence, not both.")
    if not has_upload:
        if len(pasted_text.encode("utf-8")) > MAX_UPLOAD_BYTES:
            raise ValueError("The pasted sequence text exceeds the 10 MB application limit.")
        return pasted_text
    if not upload_name or upload_bytes is None:
        raise ValueError("The uploaded sequence file could not be read. Please upload it again.")

    extension = "." + upload_name.rsplit(".", 1)[-1].lower() if "." in upload_name else ""
    if extension not in FASTA_EXTENSIONS:
        accepted = ", ".join(sorted(FASTA_EXTENSIONS))
        raise ValueError(f"Unsupported file type. Upload a FASTA or text file ({accepted}).")
    if not upload_bytes:
        raise ValueError("The uploaded file is empty.")
    if len(upload_bytes) > MAX_UPLOAD_BYTES:
        raise ValueError("The uploaded file exceeds the 10 MB limit.")

    try:
        return upload_bytes.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError("The uploaded file must be plain-text FASTA encoded as UTF-8.") from exc
