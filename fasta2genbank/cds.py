"""CDS validation: reading frames, codon_start, translation tables, partial
boundaries, internal stop detection, and protein translations.

Findings are split into two severities.  ``errors`` are *blocking*: the CDS
cannot be exported as written (malformed qualifiers or locations, a frame that
cannot be translated, an unexcused internal stop codon).  ``warnings`` are
advisory: the CDS is structurally sound but something merits a look (missing
start or stop codon, ambiguous bases, a translation that disagrees with the
sequence).  ``CdsValidationResult.valid`` is true exactly when there are no
errors.  All checks are computational; they do not establish that the encoded
protein is real.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

from Bio.Data import CodonTable
from Bio.Seq import Seq

from .features import first_qualifier, qualifier_values

VALID_TRANSLATION_TABLES = frozenset(str(n) for n in CodonTable.unambiguous_dna_by_id)
VALID_CODON_STARTS = frozenset({1, 2, 3})


@dataclass
class CdsValidationResult:
    valid: bool = True
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    coding_length: Optional[int] = None
    codon_start: int = 1
    transl_table: str = "1"
    partial_5: bool = False
    partial_3: bool = False
    translation: Optional[str] = None
    translation_length: Optional[int] = None
    internal_stop_codon: bool = False
    first_stop_codon_index: Optional[int] = None


# A CDS containing an internal stop codon is only acceptable when it carries one
# of these qualifiers (a pseudogene or a documented translational exception).
INTERNAL_STOP_EXCUSES = ("pseudo", "pseudogene", "transl_except", "exception")


def _parse_partial_flag(value: str) -> Tuple[bool, bool]:
    value = (value or "00").strip()
    if len(value) != 2 or not value.isdigit():
        return False, False
    return value[0] != "0", value[1] != "0"


def _single_value(qualifiers: dict, name: str, errors: List[str]) -> Optional[str]:
    """Return the one value of *name*, or None if absent; flag conflicting repeats."""
    if name not in qualifiers:
        return None
    values = qualifier_values(qualifiers[name])
    if not values:
        return ""
    if len(set(values)) > 1:
        errors.append(f"Qualifier /{name} has conflicting values: {', '.join(map(repr, values))}.")
    return values[0]


def validate_cds(
    sequence: str,
    start: int,
    end: int,
    strand: int,
    qualifiers: dict,
    parts: Optional[List[Tuple[int, int]]] = None,
) -> CdsValidationResult:
    errors: List[str] = []
    warnings: List[str] = []

    if strand not in (1, -1):
        errors.append(f"Strand must be 1 (plus) or -1 (minus) (got {strand!r}).")

    codon_start = 1
    raw_codon_start = _single_value(qualifiers, "codon_start", errors)
    if raw_codon_start is not None:
        try:
            codon_start = int(raw_codon_start)
        except (TypeError, ValueError):
            errors.append(f"Invalid codon_start: {raw_codon_start!r}")
    if codon_start not in VALID_CODON_STARTS:
        errors.append(f"codon_start must be 1, 2, or 3 (got {codon_start})")

    raw_table = _single_value(qualifiers, "transl_table", errors)
    transl_table = "1" if raw_table is None else raw_table.strip()
    if transl_table not in VALID_TRANSLATION_TABLES:
        errors.append(f"Invalid transl_table: {transl_table!r}")

    raw_partial = _single_value(qualifiers, "partial", errors)
    if raw_partial is not None and raw_partial.strip() and not (
        len(raw_partial.strip()) == 2 and raw_partial.strip().isdigit()
    ):
        errors.append(
            f"Malformed partial qualifier {raw_partial!r}: expected two digits such as "
            "'50' (5' partial), '03' (3' partial) or '00'."
        )

    intervals = parts if parts and len(parts) > 1 else [(start, end)]
    coding_parts: List[str] = []
    seq_len = len(sequence)

    for s, e in intervals:
        if s < 0 or e > seq_len or e <= s:
            errors.append(
                f"CDS interval {s + 1}..{e} is outside sequence bounds (1..{seq_len}) or malformed."
            )
            continue
        coding_parts.append(sequence[s:e])

    if len(intervals) > 1 and len(coding_parts) == len(intervals):
        previous = None
        for s_, e_ in intervals:
            if previous is not None:
                prev_s, prev_e = previous
                if strand == 1 and s_ < prev_e:
                    errors.append(
                        "CDS parts overlap or are not in plus-strand (ascending) transcription order."
                    )
                    break
                if strand == -1 and e_ > prev_s:
                    errors.append(
                        "CDS parts overlap or are not in minus-strand (descending) transcription order."
                    )
                    break
            previous = (s_, e_)

    if errors:
        return CdsValidationResult(
            valid=False,
            errors=errors,
            warnings=warnings,
            codon_start=codon_start,
            transl_table=transl_table,
        )

    if strand == -1:
        coding_seq = "".join(str(Seq(part).reverse_complement()) for part in coding_parts)
    else:
        coding_seq = "".join(coding_parts)

    if codon_start > 1 and len(coding_seq) >= codon_start - 1:
        coding_seq = coding_seq[codon_start - 1 :]
    elif codon_start > 1:
        errors.append(f"codon_start {codon_start} is beyond the end of a {len(coding_seq)} bp CDS.")

    coding_length = len(coding_seq)
    partial_5, partial_3 = _parse_partial_flag((raw_partial or "00"))

    if coding_length > 0 and coding_length % 3 != 0:
        if not partial_5 and not partial_3:
            errors.append(
                f"CDS coding length ({coding_length} bp) is not divisible by 3 and is not flagged partial."
            )
        else:
            warnings.append(
                f"CDS coding length ({coding_length} bp) is not divisible by 3; partial flag may account for this."
            )
    if coding_length < 3:
        errors.append(
            f"CDS is shorter than one codon ({coding_length} bp after applying codon_start)."
        )

    complete_coding_seq = coding_seq[: (len(coding_seq) // 3) * 3]
    given_translation = first_qualifier(qualifiers, "translation") or None
    derived_translation = None
    try:
        derived_translation = str(
            Seq(complete_coding_seq).translate(table=int(transl_table), cds=False)
        )
    except Exception as exc:
        if given_translation:
            errors.append(f"Could not derive translation: {exc}")

    translation = given_translation
    if translation:
        translation = str(translation).replace(" ", "").replace("\n", "")
        if derived_translation and translation.rstrip("*") != derived_translation.rstrip("*"):
            warnings.append(
                "Provided translation does not match the derived translation; "
                "check codon_start, transl_table and sequence boundaries."
            )
    else:
        translation = derived_translation

    internal_stop_codon = False
    first_stop_codon_index: Optional[int] = None
    if derived_translation:
        stop_idx = derived_translation[:-1].find("*")
        if stop_idx != -1:
            internal_stop_codon = True
            first_stop_codon_index = stop_idx + 1
            message = f"Internal stop codon detected at codon {first_stop_codon_index} (premature termination)."
            excuse = next((q for q in INTERNAL_STOP_EXCUSES if q in qualifiers), None)
            if excuse:
                warnings.append(f"{message} Allowed because the CDS carries /{excuse}.")
            else:
                errors.append(
                    f"{message} Fix the boundaries, or add /pseudo or /transl_except "
                    "if the stop codon is intentional."
                )

    # Advisory checks (never blocking): these cannot be made errors without
    # rejecting CDS features that other tools accept, e.g. alternative starts.
    if len(complete_coding_seq) >= 3 and not errors:
        try:
            table = CodonTable.unambiguous_dna_by_id[int(transl_table)]
        except (KeyError, ValueError):
            table = None
        if table is not None:
            first_codon = complete_coding_seq[:3]
            last_codon = complete_coding_seq[-3:]
            if not partial_5 and codon_start == 1 and set(first_codon) <= set("ACGT"):
                if first_codon not in table.start_codons:
                    warnings.append(
                        f"CDS is not flagged 5' partial but begins with {first_codon}, "
                        f"which is not a start codon for translation table {transl_table}."
                    )
            if len(coding_seq) % 3 == 0 and set(last_codon) <= set("ACGT"):
                if not partial_3 and last_codon not in table.stop_codons:
                    warnings.append(
                        "CDS is not flagged 3' partial but does not end with a stop codon "
                        f"(ends with {last_codon})."
                    )
                if partial_3 and last_codon in table.stop_codons:
                    warnings.append(
                        "CDS is flagged 3' partial but ends with a stop codon; "
                        "it may in fact be complete."
                    )
        if set(complete_coding_seq) - set("ACGT"):
            warnings.append(
                "CDS contains ambiguous bases (N or IUPAC codes); affected codons translate to X."
            )

    return CdsValidationResult(
        valid=not errors,
        errors=errors,
        warnings=warnings,
        coding_length=coding_length,
        codon_start=codon_start,
        transl_table=transl_table,
        partial_5=partial_5,
        partial_3=partial_3,
        translation=translation,
        translation_length=len(translation) if translation else None,
        internal_stop_codon=internal_stop_codon,
        first_stop_codon_index=first_stop_codon_index,
    )
