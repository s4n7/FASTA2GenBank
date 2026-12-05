"""Reference-guided feature transfer for NCBI GenBank / table2asn submissions."""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

from Bio.Data import CodonTable
from Bio.Seq import Seq

from .coord import (
    clip_to_sequence,
    project_reference_to_query,
    reverse_complement_blocks,
    validate_blocks,
)
from .features import (
    Feature,
    clean_qualifiers,
    first_qualifier,
    qualifier_values,
)
from .molecule import detect_molecule_type
from .provenance import (
    ALIGNMENT_SUPPORTED,
    INFERRED,
    NO_ALIGNMENT_SUPPORT,
    PARTIALLY_SUPPORTED,
    Provenance,
)
from .sequences import alignment_quality

AA1_TO_AA3 = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "Ter", "X": "Xaa",
}

MAX_ALIGNMENT_LENGTH = 250_000
# A transferred feature whose own aligned bases are less identical than this is
# treated as unsupported (even if the overall alignment passes), once it is long
# enough for the figure to mean something.
MIN_FEATURE_IDENTITY = 0.80
MIN_FEATURE_BASES_FOR_IDENTITY = 20
# A feature is withheld when at least this fraction of it lies in query regions
# that also match elsewhere in the reference.
REPEAT_OVERLAP_LIMIT = 0.5


def _ref_pos_covered(pos: int, blocks: List[tuple]) -> bool:
    return any(r0 <= pos < r1 for _, _, r0, r1 in blocks)


def _map_coord_array(
    blocks: List[tuple], ref_intervals: List[Tuple[int, int]], strand: int
) -> List[Tuple[int, int]]:
    pairs: List[Tuple[int, int]] = []
    for r_start, r_end in ref_intervals:
        if strand == 1:
            for q0, q1, r0, r1 in sorted(blocks, key=lambda b: b[2]):
                lo, hi = max(r_start, r0), min(r_end, r1)
                if lo < hi:
                    for offset in range(hi - lo):
                        pairs.append((q0 + (lo - r0) + offset, lo + offset))
        else:
            for q0, q1, r0, r1 in sorted(blocks, key=lambda b: b[2], reverse=True):
                lo, hi = max(r_start, r0), min(r_end, r1)
                if lo < hi:
                    for pos in range(hi - 1, lo - 1, -1):
                        pairs.append((q0 + (pos - r0), pos))
    return pairs


def _merged_ref_intervals(blocks: List[tuple]) -> List[Tuple[int, int]]:
    merged: List[List[int]] = []
    for _, _, r0, r1 in sorted(blocks, key=lambda b: b[2]):
        if merged and r0 <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], r1)
        else:
            merged.append([r0, r1])
    return [(a, b) for a, b in merged]


def _leading_unmapped_bases(
    ref_parts: List[Tuple[int, int]], ref_strand: int, blocks: List[tuple]
) -> int:
    """Count reference feature bases, in transcription order, before the first mapped one.

    ``ref_parts`` must be in transcription order (as produced by
    ``parse_reference_record``).  Returns the full feature length if nothing maps.
    """
    covered = _merged_ref_intervals(blocks)
    offset = 0
    for part_start, part_end in ref_parts:
        hits = [
            (max(part_start, c0), min(part_end, c1))
            for c0, c1 in covered
            if max(part_start, c0) < min(part_end, c1)
        ]
        if hits:
            if ref_strand == 1:
                return offset + (min(h[0] for h in hits) - part_start)
            return offset + (part_end - max(h[1] for h in hits))
        offset += part_end - part_start
    return offset


def _adjust_codon_start(reference_codon_start: int, leading_unmapped: int) -> Tuple[int, int]:
    """Return ``(codon_start, numbering_offset)`` for a possibly 5'-truncated CDS.

    The reference reads codons starting after ``reference_codon_start - 1`` bases.
    If the first ``leading_unmapped`` CDS bases are not in the query, the first
    complete codon in the query starts later, so ``codon_start`` must change or
    the transferred CDS is translated in the wrong frame.  ``numbering_offset``
    is the number of bases (a multiple of 3) between the reference CDS's own
    first codon and the query's first complete codon, used to keep ``c.`` and
    ``p.`` numbering aligned with the reference.
    """
    skip = max(0, reference_codon_start - 1)
    if leading_unmapped <= skip:
        return skip - leading_unmapped + 1, 0
    extra = (skip - leading_unmapped) % 3
    return extra + 1, leading_unmapped + extra - skip


def _feature_alignment_stats(
    ref_parts: List[Tuple[int, int]], blocks: List[tuple], query: str, reference: str
) -> Tuple[int, int, int]:
    """Return ``(reference_bases, mapped_bases, matching_bases)`` for a feature."""
    total = sum(e - s for s, e in ref_parts)
    mapped = matches = 0
    for part_start, part_end in ref_parts:
        for q0, _, r0, r1 in blocks:
            lo, hi = max(part_start, r0), min(part_end, r1)
            if lo >= hi:
                continue
            q_lo = q0 + (lo - r0)
            n = hi - lo
            mapped += n
            matches += sum(
                1
                for a, b in zip(query[q_lo : q_lo + n], reference[lo:hi])
                if a == b and a in "ACGT"
            )
    return total, mapped, matches


def _overlap_bases(parts: List[Tuple[int, int]], intervals: List[Tuple[int, int]]) -> int:
    total = 0
    for ps, pe in parts:
        for is_, ie in intervals:
            lo, hi = max(ps, is_), min(pe, ie)
            if lo < hi:
                total += hi - lo
    return total


def _format_aa(aa: str) -> str:
    return AA1_TO_AA3.get(aa, aa)


def _analyze_cds_variants(
    aligned_query: str,
    reference_seq: str,
    blocks: List[tuple],
    ref_cds_parts: List[Tuple[int, int]],
    ref_strand: int,
    codon_start: int,
    transl_table: int,
    subject_len: int,
    use_reverse: bool,
    numbering_offset: int = 0,
) -> Tuple[Optional[int], List[str], List[dict]]:
    pairs = _map_coord_array(blocks, ref_cds_parts, ref_strand)
    pairs = pairs[max(0, codon_start - 1) :]
    complete_len = (len(pairs) // 3) * 3
    if complete_len < 3:
        return None, [], []

    try:
        table = CodonTable.unambiguous_dna_by_id[int(transl_table)]
    except KeyError:
        table = CodonTable.unambiguous_dna_by_id[1]

    def translate_codon(codon: str) -> str:
        if codon in table.stop_codons:
            return "*"
        return table.forward_table.get(codon, "X")

    q_upper = aligned_query.upper().replace("U", "T")
    r_upper = reference_seq.upper().replace("U", "T")
    mapped_strand = -ref_strand if use_reverse else ref_strand

    stop_pair_index: Optional[int] = None
    stop_desc = ""
    other_nonsyn: List[str] = []
    variants: List[dict] = []

    for codon_idx in range(complete_len // 3):
        c_start = codon_idx * 3
        codon_pairs = pairs[c_start : c_start + 3]
        q_chars, r_chars = [], []
        diffs = []
        for pos_in_codon, (aq_pos, r_pos) in enumerate(codon_pairs):
            qb = q_upper[aq_pos]
            rb = r_upper[r_pos]
            if ref_strand == -1:
                qb = str(Seq(qb).complement())
                rb = str(Seq(rb).complement())
            q_chars.append(qb)
            r_chars.append(rb)
            if qb != rb and qb in "ACGT" and rb in "ACGT":
                diffs.append((c_start + pos_in_codon + 1 + numbering_offset, rb, qb, aq_pos))

        aa_q = translate_codon("".join(q_chars))
        aa_r = translate_codon("".join(r_chars))
        codon_num = codon_idx + 1 + numbering_offset // 3

        if diffs:
            p_chg = (
                f"p.{_format_aa(aa_r)}{codon_num}="
                if aa_q == aa_r
                else f"p.{_format_aa(aa_r)}{codon_num}{_format_aa(aa_q)}"
            )
            for c_pos, rb, qb, aq_pos in diffs:
                s_start = subject_len - (aq_pos + 1) if use_reverse else aq_pos
                variants.append(
                    {
                        "start": s_start,
                        "end": s_start + 1,
                        "strand": mapped_strand,
                        "note": f"c.{c_pos}{rb}>{qb} ({p_chg})",
                        "replace": rb.lower(),
                    }
                )

        is_last_ref_codon = (c_start + 3 == complete_len)
        if aa_q == "*" and aa_r != "*" and not is_last_ref_codon:
            if stop_pair_index is None:
                stop_pair_index = c_start + 3
                if diffs:
                    c_pos, rb, qb, _ = diffs[-1]
                    stop_desc = f"c.{c_pos}{rb}>{qb} (p.{_format_aa(aa_r)}{codon_num}Ter)"
                else:
                    stop_desc = f"p.{_format_aa(aa_r)}{codon_num}Ter"
                break
        elif diffs and aa_q != aa_r:
            c_pos, rb, qb, _ = diffs[0]
            other_nonsyn.append(f"c.{c_pos}{rb}>{qb} (p.{_format_aa(aa_r)}{codon_num}{_format_aa(aa_q)})")

    if stop_pair_index is None:
        return None, [], variants

    note = f"Premature termination codon due to {stop_desc}"
    if other_nonsyn:
        note += f"; sequence also contains {', '.join(other_nonsyn)}."
    else:
        note += "."
    return stop_pair_index, [note], variants


def _sanitize_for_submission(qualifiers: Dict, feature_key: str) -> Dict:
    cleaned = dict(qualifiers)
    if feature_key != "gene":
        cleaned.pop("gene_synonym", None)
    if feature_key == "CDS":
        cleaned.pop("protein_id", None)
        cleaned.pop("translation", None)
        if "db_xref" in cleaned:
            kept = [v for v in qualifier_values(cleaned["db_xref"]) if not v.startswith("CCDS:")]
            if not kept:
                cleaned.pop("db_xref")
            else:
                cleaned["db_xref"] = kept[0] if len(kept) == 1 else kept
    elif feature_key in ("exon", "intron"):
        cleaned.pop("inference", None)
    return cleaned


def _subtract_intervals(
    exon_parts: List[Tuple[int, int]], cds_start: int, cds_end: int, strand: int
) -> Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]:
    utr5, utr3 = [], []
    for s, e in exon_parts:
        if strand == 1:
            if s < cds_start:
                utr5.append((s, min(e, cds_start)))
            if e > cds_end:
                utr3.append((max(s, cds_end), e))
        else:
            if e > cds_end:
                utr5.append((max(s, cds_end), e))
            if s < cds_start:
                utr3.append((s, min(e, cds_start)))
    return utr5, utr3


def _inferred_utr_provenance(cds: Feature) -> Provenance:
    """Fresh provenance for a UTR derived from exon and CDS coordinates."""
    source = cds.provenance
    return Provenance(
        reference_accession=source.reference_accession,
        database=source.database,
        alignment_identity=source.alignment_identity,
        alignment_coverage=source.alignment_coverage,
        orientation=source.orientation,
        evidence_level=INFERRED,
        partial=source.partial,
        notes="Derived from transferred exon and CDS coordinates.",
    )


def _sort_features(items: List[Feature]) -> List[Feature]:
    priority = {"source": 0, "gene": 1, "5'UTR": 2, "CDS": 3}
    return sorted(items, key=lambda f: (priority.get(f.key, 4), f.start, f.end, f.key))


def transfer_annotations(
    ref_features: List[dict],
    reference,
    subject,
    match_result: Optional[object] = None,
    *,
    selected_features: Optional[List[str]] = None,
    include_notes: bool = False,
    submission_clean: bool = True,
    molecule_type_override: str = "",
    diagnostics: Optional[List[str]] = None,
) -> List[Feature]:
    """Project reference features onto *subject* and derive structural GenBank features.

    Annotations are projected through ``match_result.aligned_blocks`` only; the
    alignment is never recomputed, so the identity/coverage that gate the
    transfer describe exactly the blocks used to place features.  Mappings that
    are ambiguous (see ``MatchResult.ambiguous``) are not transferred.  Anything
    withheld, skipped or inferred is described by a human-readable line appended
    to *diagnostics* when a list is supplied, so nothing is dropped silently.
    """
    if reference is None:
        return []

    def note(message: str) -> None:
        if diagnostics is not None:
            diagnostics.append(message)

    def _filter_out(items: List[Feature]) -> List[Feature]:
        if selected_features is not None:
            allowed = set(selected_features)
            if "UTR" in allowed:
                allowed.update({"5'UTR", "3'UTR"})
            items = [f for f in items if f.key == "source" or f.key in allowed]
        return _sort_features(items)

    def _selected(key: str) -> bool:
        if selected_features is None:
            return True
        allowed = set(selected_features)
        if "UTR" in allowed:
            allowed.update({"5'UTR", "3'UTR"})
        return key in allowed

    def _prepare_ref_quals(quals: dict, key: str, projected: bool) -> Dict:
        q_dict = quals if include_notes else {k: v for k, v in quals.items() if k != "note"}
        # Repeated qualifiers (several /db_xref, /EC_number ...) are kept whole.
        cleaned = clean_qualifiers(q_dict, key, projected=projected, preserve_repeats=True)
        return _sanitize_for_submission(cleaned, key) if (projected and submission_clean) else cleaned

    if subject.identifier == reference.identifier and str(subject.seq) == str(reference.seq):
        out: List[Feature] = []
        for rf in ref_features:
            if rf.get("mixed_strand"):
                if _selected(rf["key"]):
                    note(
                        f"Skipped reference {rf['key']} at {rf['start'] + 1}..{rf['end']}: its location "
                        "mixes plus- and minus-strand parts, which cannot be represented."
                    )
                continue
            quals = _prepare_ref_quals(rf["qualifiers"], rf["key"], projected=False)
            if rf["key"] == "source" and molecule_type_override:
                quals["mol_type"] = molecule_type_override
            ref_partial = str(rf.get("partial") or "00")
            if ref_partial != "00" and "partial" not in quals:
                quals["partial"] = ref_partial
            out.append(
                Feature(
                    key=rf["key"], start=rf["start"], end=rf["end"], strand=rf["strand"],
                    source="Transferred", qualifiers=quals,
                    parts=[] if rf["key"] == "gene" else list(rf.get("parts", [])),
                    provenance=Provenance(
                        evidence_level=ALIGNMENT_SUPPORTED,
                        reference_accession=getattr(reference, "identifier", ""),
                        database="ncbi_reference", alignment_identity=1.0,
                        alignment_coverage=1.0, orientation="forward",
                        partial=ref_partial != "00",
                        notes="Submitted sequence is identical to the reference record.",
                    ),
                )
            )
        return _filter_out(out)

    if subject.length > MAX_ALIGNMENT_LENGTH or reference.length > MAX_ALIGNMENT_LENGTH:
        return [
            Feature(
                key="source", start=0, end=subject.length, strand=1, source="Manual",
                qualifiers={"mol_type": molecule_type_override or detect_molecule_type(str(subject.seq))},
                provenance=Provenance(evidence_level=NO_ALIGNMENT_SUPPORT, notes="Sequence exceeds alignment limit."),
            )
        ]

    def _source_only(notes: str) -> List[Feature]:
        """Full-length source feature only: the sequence is kept, nothing is transferred."""
        note(f"No annotations were transferred: {notes}")
        return [
            Feature(
                key="source", start=0, end=subject.length, strand=1, source="Manual",
                qualifiers={"mol_type": molecule_type_override or detect_molecule_type(str(subject.seq))},
                provenance=Provenance(
                    evidence_level=NO_ALIGNMENT_SUPPORT,
                    reference_accession=getattr(reference, "identifier", ""),
                    database="ncbi_nucleotide",
                    alignment_identity=getattr(match_result, "identity", None),
                    alignment_coverage=getattr(match_result, "query_coverage", None),
                    orientation=getattr(match_result, "orientation", "unknown"),
                    notes=notes,
                ),
            )
        ]

    if match_result is None:
        return _source_only("Reference match below annotation-transfer thresholds.")

    use_reverse = match_result.orientation == "reverse"
    aligned_query = (
        str(subject.seq.reverse_complement()) if use_reverse else str(subject.seq)
    ).upper().replace("U", "T")
    ref_seq_str = str(reference.seq).upper().replace("U", "T")

    # Project through the blocks the match was scored on.  MatchResult stores
    # reverse-orientation blocks in the original query frame; convert them into
    # the reverse-complement frame ``aligned_query`` lives in.
    blocks = [tuple(int(v) for v in block) for block in match_result.aligned_blocks]
    if use_reverse:
        blocks = reverse_complement_blocks(blocks, subject.length)
    block_problems = validate_blocks(blocks, subject.length, reference.length)
    if block_problems:
        return _source_only(
            "Alignment blocks are inconsistent with the supplied sequences: " + block_problems[0]
        )
    if not blocks:
        return _source_only("No usable alignment blocks: the sequence does not align to the reference.")

    identity, q_cov, _ = alignment_quality(aligned_query, ref_seq_str, blocks)
    aligned_bases = sum(q1 - q0 for q0, q1, _, _ in blocks)
    # Ambiguity is reported first: it is the more informative explanation.
    if getattr(match_result, "ambiguous", False):
        reasons = " ".join(getattr(match_result, "ambiguity_reasons", []) or [])
        return _source_only(
            "Ambiguous or repetitive mapping; annotations were not transferred. " + reasons
        )

    if identity < 0.90 or q_cov < 0.50 or aligned_bases < 30:
        shortfalls = []
        if identity < 0.90:
            shortfalls.append(f"sequence identity {identity:.1%} (needs at least 90%)")
        if q_cov < 0.50:
            shortfalls.append(f"query coverage {q_cov:.1%} (needs at least 50%)")
        if aligned_bases < 30:
            shortfalls.append(f"{aligned_bases} aligned bases (needs at least 30)")
        return _source_only(
            "Reference match below annotation-transfer thresholds: " + "; ".join(shortfalls) + "."
        )

    repeat_intervals = [tuple(iv) for iv in getattr(match_result, "repetitive_query_intervals", []) or []]

    has_query_introns = any(
        (b2[0] - b1[1]) >= 20 and abs(b2[2] - b1[3]) <= 3
        for b1, b2 in zip(blocks, blocks[1:])
    )

    features: List[Feature] = []
    ref_source = next((rf for rf in ref_features if rf["key"] == "source"), None)
    if ref_source is not None:
        src_quals = _prepare_ref_quals(ref_source["qualifiers"], "source", projected=True)
        if molecule_type_override:
            src_quals["mol_type"] = molecule_type_override
        elif first_qualifier(src_quals, "mol_type").lower() in ("mrna", "cdna") and has_query_introns:
            src_quals["mol_type"] = "genomic DNA"
        features.append(
            Feature(
                key="source", start=0, end=subject.length, strand=1, source="Transferred",
                qualifiers=src_quals,
                provenance=Provenance(
                    evidence_level=ALIGNMENT_SUPPORTED if (identity >= 0.90 and q_cov >= 0.80) else PARTIALLY_SUPPORTED,
                    reference_accession=getattr(reference, "identifier", ""),
                    database="ncbi_nucleotide", alignment_identity=identity,
                    alignment_coverage=q_cov, orientation=match_result.orientation,
                ),
            )
        )

    projected_meta: List[dict] = []
    cds_variants: List[dict] = []
    mapped_cds_positions: set = set()

    for rf in ref_features:
        key = rf["key"]
        if key == "source":
            continue
        ref_parts = list(rf.get("parts") or [(rf["start"], rf["end"])])
        ref_strand = rf["strand"]
        label = " ".join(
            part for part in (key, first_qualifier(rf["qualifiers"], "gene"), f"({rf['start'] + 1}..{rf['end']})") if part
        )
        if rf.get("mixed_strand"):
            if _selected(key):
                note(
                    f"Skipped reference {label}: its location mixes plus- and minus-strand parts, "
                    "which a single-strand feature cannot represent."
                )
            continue

        first_s, first_e = ref_parts[0]
        last_s, last_e = ref_parts[-1]
        if ref_strand == 1:
            partial_5 = not _ref_pos_covered(first_s, blocks)
            partial_3 = not _ref_pos_covered(last_e - 1, blocks)
        else:
            partial_5 = not _ref_pos_covered(first_e - 1, blocks)
            partial_3 = not _ref_pos_covered(last_s, blocks)
        # A reference feature that is itself partial (<1..>500) stays partial.
        ref_partial = str(rf.get("partial") or "00")
        partial_5 = partial_5 or ref_partial[0] != "0"
        partial_3 = partial_3 or ref_partial[1] != "0"

        projected_parts: List[Tuple[int, int]] = []
        ref_part_end_covered = True
        for rs, re_ in ref_parts:
            mapped_intervals = project_reference_to_query((rs, re_), blocks)
            for s, e in mapped_intervals:
                ms, me = (subject.length - e, subject.length - s) if use_reverse else (s, e)
                ms, me = clip_to_sequence((ms, me), subject.length)
                if me > ms:
                    projected_parts.append((ms, me))
            if mapped_intervals:
                ref_part_end_covered = _ref_pos_covered((re_ - 1) if ref_strand == 1 else rs, blocks)

        if not projected_parts:
            continue

        ref_total, ref_mapped, ref_matches = _feature_alignment_stats(
            ref_parts, blocks, aligned_query, ref_seq_str
        )
        feature_identity = (ref_matches / ref_mapped) if ref_mapped else 0.0
        if ref_mapped >= MIN_FEATURE_BASES_FOR_IDENTITY and feature_identity < MIN_FEATURE_IDENTITY:
            if _selected(key):
                note(
                    f"Skipped {label}: its aligned region is only {feature_identity:.0%} identical "
                    "to the reference, too low to transfer reliably."
                )
            continue
        if repeat_intervals:
            mapped_len = sum(e - s for s, e in projected_parts)
            repeat_len = _overlap_bases(projected_parts, repeat_intervals)
            if mapped_len and repeat_len / mapped_len >= REPEAT_OVERLAP_LIMIT:
                if _selected(key):
                    note(
                        f"Skipped {label}: {repeat_len / mapped_len:.0%} of it lies in sequence that also "
                        "matches other places in the reference, so its placement is ambiguous."
                    )
                continue
        fully_mapped = ref_mapped == ref_total
        if not fully_mapped and _selected(key):
            note(
                f"{label}: only {ref_mapped / ref_total:.0%} of the reference feature maps through "
                "the alignment; it is labelled partially supported."
            )

        mapped_strand = -ref_strand if use_reverse else ref_strand
        projected_parts.sort(key=lambda p: p[0], reverse=(mapped_strand == -1))
        quals = _prepare_ref_quals(rf["qualifiers"], key, projected=True)

        orig_cds_start = min(s for s, _ in projected_parts)
        orig_cds_end = max(e for _, e in projected_parts)
        if key == "CDS":
            ref_codon_start = int(first_qualifier(quals, "codon_start", "1") or 1)
            transl_table = int(first_qualifier(quals, "transl_table", "1") or 1)
            # If the CDS is 5'-truncated in the query its reading frame shifts
            # relative to the reference; recompute codon_start accordingly.
            leading = _leading_unmapped_bases(ref_parts, ref_strand, blocks)
            codon_start, numbering_offset = _adjust_codon_start(ref_codon_start, leading)
            if codon_start != ref_codon_start or "codon_start" in quals:
                quals["codon_start"] = str(codon_start)
            stop_idx, stop_notes, found_vars = _analyze_cds_variants(
                aligned_query, ref_seq_str, blocks, ref_parts, ref_strand,
                codon_start, transl_table, subject.length, use_reverse,
                numbering_offset,
            )
            cds_variants.extend(found_vars)
            for v in found_vars:
                mapped_cds_positions.add(v["start"])
            if stop_idx is not None:
                pairs = _map_coord_array(blocks, ref_parts, ref_strand)[max(0, codon_start - 1) :]
                trunc_pairs = pairs[:stop_idx]
                if trunc_pairs:
                    aq_sorted = sorted(aq for aq, _ in trunc_pairs)
                    runs: List[Tuple[int, int]] = []
                    r_s = r_e = aq_sorted[0]
                    for pos in aq_sorted[1:]:
                        if pos == r_e + 1:
                            r_e = pos
                        else:
                            runs.append((r_s, r_e + 1))
                            r_s = r_e = pos
                    runs.append((r_s, r_e + 1))
                    new_parts = [
                        (subject.length - e, subject.length - s) if use_reverse else (s, e)
                        for s, e in runs
                    ]
                    new_parts.sort(key=lambda p: p[0], reverse=(mapped_strand == -1))
                    projected_parts = new_parts
                    partial_3 = False
                    existing_note = quals.get("note")
                    if isinstance(existing_note, list):
                        quals["note"] = existing_note + [stop_notes[0]]
                    elif existing_note:
                        quals["note"] = f"{existing_note} {stop_notes[0]}".strip()
                    else:
                        quals["note"] = stop_notes[0]

        if partial_5 or partial_3:
            quals["partial"] = f"{'5' if partial_5 else '0'}{'3' if partial_3 else '0'}"

        is_partial = partial_5 or partial_3
        # Support is judged on the feature itself (every reference base mapped,
        # both ends aligned, high identity), not on how much unrelated flank the
        # query carries.  It is computational alignment support only.
        evidence = (
            ALIGNMENT_SUPPORTED
            if (fully_mapped and not is_partial and feature_identity >= 0.90)
            else PARTIALLY_SUPPORTED
        )
        feat = Feature(
            key=key,
            start=min(s for s, _ in projected_parts),
            end=max(e for _, e in projected_parts),
            strand=mapped_strand,
            source="Transferred",
            qualifiers=quals,
            parts=([] if key == "gene" else projected_parts if len(projected_parts) > 1 else []),
            provenance=Provenance(
                evidence_level=evidence,
                reference_accession=getattr(reference, "identifier", ""),
                database="ncbi_reference", alignment_identity=identity,
                alignment_coverage=q_cov, orientation=match_result.orientation,
                partial=is_partial,
                notes="" if fully_mapped else f"{ref_mapped}/{ref_total} reference bases aligned",
            ),
        )
        features.append(feat)
        projected_meta.append({
            "feature": feat, "ref_start": rf["start"], "ref_end": rf["end"],
            "ref_end_covered": ref_part_end_covered,
            "orig_start": orig_cds_start, "orig_end": orig_cds_end,
        })

    has_ref_introns = any(f.key == "intron" for f in features)
    has_ref_utrs = any(f.key in ("5'UTR", "3'UTR") for f in features)

    exons_by_group: Dict[Tuple[int, str], List[dict]] = {}
    for meta in projected_meta:
        feat = meta["feature"]
        if feat.key == "exon":
            exons_by_group.setdefault((feat.strand, first_qualifier(feat.qualifiers, "gene")), []).append(meta)

    for (strand, gene_name), grp_metas in exons_by_group.items():
        grp_metas.sort(key=lambda m: m["feature"].start, reverse=(strand == -1))
        for idx, meta in enumerate(grp_metas, start=1):
            meta["feature"].qualifiers.setdefault("number", str(idx))

        if not has_ref_introns:
            ref_gene_exons = [
                rf for rf in ref_features
                if rf["key"] == "exon" and (
                    not gene_name or first_qualifier(rf["qualifiers"], "gene") == gene_name
                )
            ]
            max_ref_exon_end = max((rf["end"] for rf in ref_gene_exons), default=0)
            min_ref_exon_start = min((rf["start"] for rf in ref_gene_exons), default=0)

            for idx in range(len(grp_metas) - 1):
                e1, e2 = grp_metas[idx]["feature"], grp_metas[idx + 1]["feature"]
                i_start, i_end = (e1.end, e2.start) if strand == 1 else (e2.end, e1.start)
                if i_end - i_start >= 20:
                    iq = {"number": str(idx + 1), **({"gene": gene_name} if gene_name else {})}
                    features.append(
                        Feature(
                            key="intron", start=i_start, end=i_end, strand=strand,
                            source="Transferred", qualifiers=iq,
                            provenance=Provenance(
                                evidence_level=INFERRED,
                                reference_accession=getattr(reference, "identifier", ""),
                                database="ncbi_reference", alignment_identity=identity,
                                alignment_coverage=q_cov, orientation=match_result.orientation,
                                notes="Inferred from the unaligned gap between two aligned exons.",
                            ),
                        )
                    )

            last_meta = grp_metas[-1]
            last_exon = last_meta["feature"]
            has_more_ref = (
                (last_meta["ref_end"] < max_ref_exon_end)
                if (last_exon.strand == 1 if not use_reverse else last_exon.strand == -1)
                else (last_meta["ref_start"] > min_ref_exon_start)
            )
            if has_more_ref and last_meta["ref_end_covered"]:
                q_upper = str(subject.seq).upper().replace("U", "T")
                trailing = None
                if strand == 1 and last_exon.end + 2 <= subject.length:
                    if q_upper[last_exon.end : last_exon.end + 2] in ("GT", "GC"):
                        trailing = (last_exon.end, subject.length)
                elif strand == -1 and last_exon.start >= 2:
                    donor_rc = str(Seq(q_upper[last_exon.start - 2 : last_exon.start]).reverse_complement())
                    if donor_rc in ("GT", "GC"):
                        trailing = (0, last_exon.start)
                if trailing is not None:
                    i_start, i_end = trailing
                    iq = {"number": str(len(grp_metas)), "partial": "03", **({"gene": gene_name} if gene_name else {})}
                    features.append(
                        Feature(
                            key="intron", start=i_start, end=i_end, strand=strand,
                            source="Transferred", qualifiers=iq,
                            provenance=Provenance(
                                evidence_level=INFERRED,
                                reference_accession=getattr(reference, "identifier", ""),
                                database="ncbi_reference", alignment_identity=identity,
                                alignment_coverage=q_cov, orientation=match_result.orientation,
                                partial=True,
                                notes="Inferred from a splice-donor motif after the last aligned exon; "
                                      "this flank is not aligned to the reference.",
                            ),
                        )
                    )
                    note(
                        f"Inferred a partial intron over the unaligned flank at {i_start + 1}..{i_end} "
                        "from a splice-donor motif (GT/GC) after the last aligned exon; the flank itself "
                        "does not align to the reference. Remove it if this is not wanted."
                    )
                    for meta in projected_meta:
                        gf = meta["feature"]
                        if gf.key == "gene" and gf.strand == strand and first_qualifier(gf.qualifiers, "gene") == gene_name:
                            gf.start = min(gf.start, i_start)
                            gf.end = max(gf.end, i_end)
                            gf.provenance.partial = True
                            gf.provenance.notes = "; ".join(
                                part for part in (
                                    gf.provenance.notes,
                                    "Extended over an unaligned flank to include the inferred partial intron.",
                                ) if part
                            )

    if not has_ref_utrs:
        for meta in projected_meta:
            cds = meta["feature"]
            if cds.key != "CDS":
                continue
            gene_name = first_qualifier(cds.qualifiers, "gene")
            grp_exons = exons_by_group.get((cds.strand, gene_name), [])
            exon_parts = [part for em in grp_exons for part in em["feature"].intervals()]
            if not exon_parts:
                continue
            utr5, utr3 = _subtract_intervals(exon_parts, meta["orig_start"], meta["orig_end"], cds.strand)
            if utr5:
                first_exon_partial = grp_exons[0]["feature"].qualifiers.get("partial", "00")[0] != "0"
                utr5_quals = {
                    **({"gene": gene_name} if gene_name else {}),
                    **({"partial": "50"} if first_exon_partial else {}),
                }
                features.append(
                    Feature(
                        key="5'UTR", start=min(s for s, _ in utr5), end=max(e for _, e in utr5),
                        strand=cds.strand, source="Transferred", qualifiers=utr5_quals,
                        parts=utr5 if len(utr5) > 1 else [], provenance=_inferred_utr_provenance(cds),
                    )
                )
            if utr3 and cds.qualifiers.get("partial", "00")[1] == "0":
                last_exon_partial = grp_exons[-1]["feature"].qualifiers.get("partial", "00")[1] != "0"
                utr3_quals = {
                    **({"gene": gene_name} if gene_name else {}),
                    **({"partial": "03"} if last_exon_partial else {}),
                }
                features.append(
                    Feature(
                        key="3'UTR", start=min(s for s, _ in utr3), end=max(e for _, e in utr3),
                        strand=cds.strand, source="Transferred", qualifiers=utr3_quals,
                        parts=utr3 if len(utr3) > 1 else [], provenance=_inferred_utr_provenance(cds),
                    )
                )

    if selected_features and "variation" in selected_features:
        seen_vars = set()
        for v in cds_variants:
            vk = (v["start"], v["end"], v["note"])
            if vk in seen_vars:
                continue
            seen_vars.add(vk)
            features.append(
                Feature(
                    key="variation", start=v["start"], end=v["end"], strand=v["strand"],
                    source="Transferred",
                    qualifiers={"note": v["note"], "replace": v["replace"]},
                    provenance=Provenance(
                        evidence_level=ALIGNMENT_SUPPORTED,
                        reference_accession=getattr(reference, "identifier", ""),
                        database="ncbi_reference", alignment_identity=identity,
                        alignment_coverage=q_cov, orientation=match_result.orientation,
                    ),
                )
            )
        q_upper = aligned_query.upper().replace("U", "T")
        r_upper = ref_seq_str.upper().replace("U", "T")
        for q0, q1, r0, r1 in blocks:
            for off in range(min(q1 - q0, r1 - r0)):
                aq_pos = q0 + off
                s_pos = subject.length - (aq_pos + 1) if use_reverse else aq_pos
                if s_pos in mapped_cds_positions:
                    continue
                qb, rb = q_upper[aq_pos], r_upper[r0 + off]
                if qb != rb and qb in "ACGT" and rb in "ACGT":
                    vk = (s_pos, s_pos + 1, f"{rb}>{qb}")
                    if vk in seen_vars:
                        continue
                    seen_vars.add(vk)
                    features.append(
                        Feature(
                            key="variation", start=s_pos, end=s_pos + 1,
                            strand=-1 if use_reverse else 1, source="Transferred",
                            qualifiers={"note": f"Reference {rb} -> {qb}", "replace": rb.lower()},
                            provenance=Provenance(
                                evidence_level=ALIGNMENT_SUPPORTED,
                                reference_accession=getattr(reference, "identifier", ""),
                                database="ncbi_reference", alignment_identity=identity,
                                alignment_coverage=q_cov, orientation=match_result.orientation,
                            ),
                        )
                    )

    return _filter_out(features)
