"""Sequence handling: FASTA parsing, reference lookup from NCBI, validation."""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass
from io import StringIO
from typing import List, Optional, Tuple

from Bio import SeqIO
from Bio.Seq import Seq

from .ncbi import NcbiClient

VALID_NUCLEOTIDE_LETTERS = frozenset("ACGTURYSWKMBDHVN-")

IUPAC_TO_BASE = {
    "R": "A", "Y": "C", "S": "G", "W": "A", "K": "G", "M": "A",
    "B": "C", "D": "A", "H": "A", "V": "A", "N": "N", "U": "T",
}


def map_iupac_bases(seq: str) -> str:
    """Map IUPAC ambiguity codes to representative bases while keeping N."""
    return "".join(IUPAC_TO_BASE.get(base, base) for base in seq.upper())


@dataclass
class Sequence:
    """A single validated nucleotide sequence with its identifier."""

    identifier: str
    seq: Seq

    @property
    def length(self) -> int:
        return len(self.seq)

    def __len__(self) -> int:
        return self.length

    def __str__(self) -> str:
        return str(self.seq)


def sequence_from_text(seq: str, identifier: str = "sequence") -> Sequence:
    cleaned = re.sub(r"\s+", "", (seq or "").upper())
    invalid = set(cleaned) - VALID_NUCLEOTIDE_LETTERS
    if invalid:
        raise ValueError(
            f"Invalid DNA characters: {', '.join(sorted(invalid))}. "
            "Only nucleotide bases and IUPAC ambiguity codes are allowed."
        )
    if not cleaned:
        raise ValueError("Sequence must contain at least one nucleotide.")
    return Sequence(identifier=identifier, seq=Seq(cleaned))


def parse_fasta(text: str, default_identifier: str = "sequence") -> List[Sequence]:
    content = (text or "").strip()
    if not content:
        raise ValueError("Provide a FASTA file or DNA sequence.")
    if not content.startswith(">"):
        content = f">{default_identifier}\n{content}"
    records = list(SeqIO.parse(StringIO(content), "fasta"))
    if not records:
        raise ValueError("No FASTA records were found.")

    sequences: List[Sequence] = []
    seen = set()
    for record in records:
        identifier = (record.id or "").strip() or default_identifier
        seq_str = str(record.seq).upper()
        invalid = set(seq_str) - VALID_NUCLEOTIDE_LETTERS
        if invalid:
            raise ValueError(f"{identifier}: invalid DNA symbols: {', '.join(sorted(invalid))}")
        if len(seq_str) == 0:
            raise ValueError(f"{identifier}: sequence is empty.")
        if identifier in seen:
            raise ValueError(f"Duplicate FASTA identifier: {identifier}")
        seen.add(identifier)
        sequences.append(Sequence(identifier=identifier, seq=Seq(seq_str)))
    return sequences


def safe_filename(identifier: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", identifier).strip("._")
    return cleaned or "sequence"


def fetch_reference_by_query(
    client: NcbiClient, gene: str, organism: str, refseq_only: bool = True
) -> List[dict]:
    return client.find_reference(gene=gene, organism=organism, refseq_only=refseq_only)


def fetch_reference_fasta(client: NcbiClient, id_list: List[str]) -> str:
    return client.fetch_reference_fasta(id_list)


def fetch_reference_genbank(client: NcbiClient, id_list: List[str]) -> str:
    return client.fetch_reference_genbank(id_list)


def find_gene_location(client: NcbiClient, gene: str, organism: str = "") -> Optional[dict]:
    return client.find_gene_location(gene=gene, organism=organism)


def fetch_reference_region(
    client: NcbiClient, accession: str, start: int, end: int
) -> str:
    return client.fetch_reference_genbank([accession], seq_start=start, seq_stop=end)


def _location_partial_flag(loc, strand: int) -> str:
    """Return the two-character ``partial`` flag encoded by a location's fuzzy ends.

    ``<``/``>`` markers are mapped to transcriptional 5'/3' ends: on the plus
    strand the first part's start and the last part's end; on the minus strand
    the first part's end and the last part's start (parts are in transcription
    order).  The result uses the same ``"50"``/``"03"``/``"53"``/``"00"``
    convention as the ``partial`` qualifier.
    """
    from Bio.SeqFeature import AfterPosition, BeforePosition

    parts = list(getattr(loc, "parts", None) or [loc])
    first, last = parts[0], parts[-1]
    if strand == -1:
        partial_5 = isinstance(first.end, AfterPosition)
        partial_3 = isinstance(last.start, BeforePosition)
    else:
        partial_5 = isinstance(first.start, BeforePosition)
        partial_3 = isinstance(last.end, AfterPosition)
    return f"{'5' if partial_5 else '0'}{'3' if partial_3 else '0'}"


def parse_reference_record(text: str) -> Tuple[Optional[Sequence], List[dict]]:
    from Bio.SeqFeature import CompoundLocation
    from .features import FEATURE_TYPES

    records = list(SeqIO.parse(StringIO(text), "genbank"))
    if not records:
        return None, []

    record = records[0]
    sequence = Sequence(identifier=record.id, seq=record.seq)
    features: List[dict] = []
    for feat in record.features:
        if feat.type not in FEATURE_TYPES:
            continue
        loc = feat.location
        start = int(loc.start)
        end = int(loc.end)
        strand = int(loc.strand) if loc.strand is not None else 1
        parts: List[Tuple[int, int]] = []
        if isinstance(loc, CompoundLocation):
            parts = [(int(part.start), int(part.end)) for part in loc.parts]
        # A compound location whose parts lie on different strands cannot be
        # represented by a single-strand Feature; flag it instead of silently
        # assigning every part the first strand.
        mixed_strand = len({getattr(part, "strand", None) for part in loc.parts}) > 1
        features.append(
            {
                "key": feat.type,
                "start": start,
                "end": end,
                "strand": strand,
                "qualifiers": dict(feat.qualifiers),
                "parts": parts,
                "partial": _location_partial_flag(loc, strand),
                "mixed_strand": mixed_strand,
            }
        )
    return sequence, features


def parse_reference_genbank(text: str) -> List[dict]:
    _, features = parse_reference_record(text)
    return features


def align_by_seeds(
    query: str,
    reference: str,
    k: int = 15,
    min_hits: int = 5,
    min_span: int = 30,
) -> List[tuple]:
    q = (query or "").upper().replace("U", "T")
    r = (reference or "").upper().replace("U", "T")
    if len(q) < k or len(r) < k:
        return []

    index = defaultdict(list)
    for i in range(len(r) - k + 1):
        mer = r[i : i + k]
        if set(mer) - set("ACGT") or len(set(mer)) < 2:
            continue
        index[mer].append(i)

    diagonals: dict[int, list[int]] = {}
    for j in range(len(q) - k + 1):
        mer = q[j : j + k]
        positions = index.get(mer)
        if not positions or len(positions) > 50:
            continue
        for i in positions:
            diagonal = i - j
            stats = diagonals.get(diagonal)
            if stats is None:
                diagonals[diagonal] = [1, j, j + k, i, i + k]
            else:
                stats[0] += 1
                stats[1] = min(stats[1], j)
                stats[2] = max(stats[2], j + k)
                stats[3] = min(stats[3], i)
                stats[4] = max(stats[4], i + k)

    candidates: List[tuple] = []
    for count, q0, q1, r0, r1 in diagonals.values():
        span = q1 - q0
        if span < min_span or count < min_hits:
            continue
        if (count * k) / span < 0.2:
            continue
        candidates.append((count, q0, q1, r0, r1))

    candidates.sort(key=lambda item: item[1])
    blocks: List[tuple] = []
    for count, q0, q1, r0, r1 in candidates:
        if blocks and q0 < blocks[-1][1] - k:
            if count > blocks[-1][4]:
                blocks[-1] = (q0, q1, r0, r1, count)
            continue
        blocks.append((q0, q1, r0, r1, count))

    return [(q0, q1, r0, r1) for q0, q1, r0, r1, _ in blocks]


def _align_pairwise(query: str, reference: str) -> List[tuple]:
    try:
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5
        alignments = aligner.align(query, reference)
        if not alignments:
            return []
        coordinates = alignments[0].coordinates
        blocks: List[tuple] = []
        for index in range(coordinates.shape[1] - 1):
            q0, q1 = int(coordinates[0, index]), int(coordinates[0, index + 1])
            r0, r1 = int(coordinates[1, index]), int(coordinates[1, index + 1])
            q_span, r_span = q1 - q0, r1 - r0
            if q_span > 0 and r_span > 0:
                if q_span != r_span:
                    return []
                blocks.append((q0, q1, r0, r1))
        return blocks
    except Exception:
        return []


def _align_semiglobal(query: str, reference: str) -> List[tuple]:
    """Overlap alignment allowing terminal overhangs on either sequence."""
    try:
        from Bio.Align import PairwiseAligner

        aligner = PairwiseAligner()
        aligner.mode = "global"
        aligner.match_score = 2
        aligner.mismatch_score = -2
        aligner.open_gap_score = -5
        aligner.extend_gap_score = -0.5
        if hasattr(aligner, "left_deletion_score"):
            aligner.left_deletion_score = 0
            aligner.right_deletion_score = 0
            aligner.left_insertion_score = 0
            aligner.right_insertion_score = 0
        else:  # Biopython < 1.85 compatibility
            aligner.query_left_gap_score = 0
            aligner.query_right_gap_score = 0
            aligner.target_left_gap_score = 0
            aligner.target_right_gap_score = 0
        alignment = aligner.align(query, reference)[0]
        coordinates = alignment.coordinates
        blocks: List[tuple] = []
        for index in range(coordinates.shape[1] - 1):
            q0, q1 = int(coordinates[0, index]), int(coordinates[0, index + 1])
            r0, r1 = int(coordinates[1, index]), int(coordinates[1, index + 1])
            q_span, r_span = q1 - q0, r1 - r0
            if q_span > 0 and r_span > 0 and q_span == r_span:
                blocks.append((q0, q1, r0, r1))
        return blocks
    except Exception:
        return []


def _blocks_identity(query: str, reference: str, blocks: List[tuple]) -> float:
    aligned = matches = 0
    for q0, q1, r0, r1 in blocks:
        n = min(q1 - q0, r1 - r0)
        if n <= 0:
            continue
        a = query[q0 : q0 + n].upper().replace("U", "T")
        b = reference[r0 : r0 + n].upper().replace("U", "T")
        aligned += n
        matches += sum(x == y for x, y in zip(a, b))
    return matches / aligned if aligned else 0.0


def _terminal_cluster_identity(
    query: str, reference: str, cluster: List[tuple]
) -> float:
    """Identity of a run of blocks over its whole footprint, gaps counted as mismatches."""
    matches = 0
    for q0, q1, r0, r1 in cluster:
        n = min(q1 - q0, r1 - r0)
        matches += sum(
            1 for a, b in zip(query[q0 : q0 + n], reference[r0 : r0 + n]) if a == b
        )
    q_footprint = cluster[-1][1] - cluster[0][0]
    r_footprint = cluster[-1][3] - cluster[0][2]
    footprint = max(q_footprint, r_footprint)
    return matches / footprint if footprint else 0.0


def _trim_terminal_spurs(query: str, reference: str, blocks: List[tuple]) -> List[tuple]:
    """Drop short, low-identity terminal blocks separated by a gap.

    A forced alignment of unrelated flanking sequence often shows up as a *run*
    of tiny blocks that each look acceptable on their own but are poor
    together (e.g. an intron start aligned onto the next exon).  Such terminal
    runs are judged as a whole, over their full footprint including the gaps
    between fragments.
    """
    trimmed = list(blocks)
    while len(trimmed) >= 2:
        # Terminal cluster of >= 2 short fragments judged by footprint identity.
        dropped = False
        for at_end in (False, True):
            ordered = trimmed[::-1] if at_end else trimmed
            size = 0
            while (
                size < len(ordered) - 1  # always leave an anchor block
                and (ordered[size][1] - ordered[size][0]) <= 30
                and abs(ordered[size][1] - ordered[0][1] if at_end else ordered[size][1] - ordered[0][0]) <= 60
            ):
                size += 1
            if size >= 2:
                cluster = ordered[:size][::-1] if at_end else ordered[:size]
                if _terminal_cluster_identity(query, reference, cluster) < 0.80:
                    trimmed = trimmed[:-size] if at_end else trimmed[size:]
                    dropped = True
                    break
        if dropped:
            continue
        q0, q1, r0, r1 = trimmed[0]
        span = q1 - q0
        has_gap = (trimmed[1][0] - q1) > 0 or (trimmed[1][2] - r1) > 0
        if has_gap and span <= 30 and _blocks_identity(query, reference, [trimmed[0]]) < 0.80:
            trimmed.pop(0)
            continue
        q0, q1, r0, r1 = trimmed[-1]
        span = q1 - q0
        has_gap = (q0 - trimmed[-2][1]) > 0 or (r0 - trimmed[-2][3]) > 0
        if has_gap and span <= 30 and _blocks_identity(query, reference, [trimmed[-1]]) < 0.80:
            trimmed.pop()
            continue
        break
    return trimmed


def _splice_score(intron_seq: str) -> int:
    if len(intron_seq) < 4:
        return 0
    donor, acceptor = intron_seq[:2], intron_seq[-2:]
    if donor == "GT" and acceptor == "AG":
        return 3
    if donor == "GC" and acceptor == "AG":
        return 2
    if donor == "AT" and acceptor == "AC":
        return 1
    return 0


def _snap_splice_junctions(query: str, reference: str, blocks: List[tuple]) -> List[tuple]:
    """Snap large query-intron gaps onto canonical splice sites (GT-AG / GC-AG)."""
    if len(blocks) < 2:
        return blocks
    q = query.upper().replace("U", "T")
    r = reference.upper().replace("U", "T")
    out = list(blocks)
    window = 6
    for idx in range(len(out) - 1):
        q0, q1, r0, r1 = out[idx]
        q2, q3, r2, r3 = out[idx + 1]
        if r1 != r2 or (q2 - q1) < 20:
            continue

        def eval_delta(d: int) -> Optional[Tuple[int, int, int]]:
            if (q1 + d) <= q0 or (q2 + d) >= q3 or (r1 + d) <= r0 or (r2 + d) >= r3:
                return None
            if (q2 + d) - (q1 + d) < 4:
                return None
            matches = 0
            for off in range(-window, window):
                ri = r1 + off
                qi = (q1 + off) if off < d else (q2 + off)
                if 0 <= ri < len(r) and 0 <= qi < len(q) and q[qi] == r[ri]:
                    matches += 1
            return (matches, _splice_score(q[q1 + d : q2 + d]), -abs(d))

        base = eval_delta(0)
        if base is None:
            continue
        best_d, best_key = 0, base
        for d in range(-window, window + 1):
            cand = eval_delta(d)
            if cand is not None and cand > best_key:
                best_key, best_d = cand, d
        if best_d != 0:
            out[idx] = (q0, q1 + best_d, r0, r1 + best_d)
            out[idx + 1] = (q2 + best_d, q3, r2 + best_d, r3)
    return _snap_terminal_donor(q, r, out)


def _snap_terminal_donor(query: str, reference: str, blocks: List[tuple]) -> List[tuple]:
    """Pull the last exon's end back onto a splice donor in a spliced alignment.

    If the alignment is spliced (it contains a query-intron gap), the reference
    continues past the last block and unaligned query follows it, then that
    tail is probably the next intron.  When its first base coincidentally
    equals the next reference base, the aligner extends the last exon by one or
    two bases into the intron's ``GT``/``GC`` donor.  Move the end back so the
    donor dinucleotide starts exactly at the exon boundary.  Alignments with no
    internal intron gap are never touched, so ordinary flanks are not shortened.
    """
    spliced = any(
        b[2] == a[3] and (b[0] - a[1]) >= 20 for a, b in zip(blocks, blocks[1:])
    )
    if not spliced:
        return blocks
    q0, q1, r0, r1 = blocks[-1]
    if r1 >= len(reference) or q1 + 2 > len(query):
        return blocks
    if query[q1 : q1 + 2] in ("GT", "GC"):
        return blocks  # the donor already starts exactly at the exon boundary
    for overshoot in (1, 2):
        donor = query[q1 - overshoot : q1 - overshoot + 2]
        if (q1 - q0) > overshoot and donor in ("GT", "GC"):
            return blocks[:-1] + [(q0, q1 - overshoot, r0, r1 - overshoot)]
    return blocks


def align_naive(query: str, reference: str) -> List[tuple]:
    q = (query or "").upper().replace("U", "T")
    r = (reference or "").upper().replace("U", "T")
    if len(q) < 3 or len(r) < 3:
        return []
    if len(q) * len(r) <= 4_000_000:
        local_blocks = _align_pairwise(q, r)
        if local_blocks:
            local_cov = sum(q1 - q0 for q0, q1, _, _ in local_blocks) / len(q)
            semi_blocks = _align_semiglobal(q, r) if local_cov < 0.995 else []
            chosen = local_blocks
            if semi_blocks:
                semi_cov = sum(q1 - q0 for q0, q1, _, _ in semi_blocks) / len(q)
                semi_identity = _blocks_identity(q, r, semi_blocks)
                local_identity = _blocks_identity(q, r, local_blocks)
                if semi_cov > local_cov and semi_identity >= max(0.85, local_identity - 0.08):
                    chosen = semi_blocks
            chosen = _trim_terminal_spurs(q, r, chosen)
            return _snap_splice_junctions(q, r, chosen)
    return _snap_splice_junctions(q, r, align_by_seeds(q, r))


def alignment_identity(
    query: str, reference: str, blocks: List[tuple], reverse: bool = False
) -> Tuple[float, int]:
    if not blocks:
        return 0.0, 0
    total_aligned = 0
    total_matches = 0
    q = query.upper().replace("U", "T")
    r = reference.upper().replace("U", "T")
    for q0, q1, r0, r1 in blocks:
        q_seg = q[q0:q1]
        r_seg = r[r0:r1]
        if reverse:
            q_seg = str(Seq(q_seg).reverse_complement())
        length = min(len(q_seg), len(r_seg))
        if length == 0:
            continue
        total_aligned += length
        total_matches += sum(1 for a, b in zip(q_seg, r_seg) if a == b and a in "ACGT")
    if total_aligned == 0:
        return 0.0, 0
    return total_matches / total_aligned, total_aligned


def alignment_coverage(query_length: int, blocks: List[tuple]) -> float:
    if query_length <= 0 or not blocks:
        return 0.0
    covered = set()
    for q0, q1, _, _ in blocks:
        for pos in range(max(0, q0), min(query_length, q1)):
            covered.add(pos)
    return len(covered) / query_length


def alignment_quality(
    query: str, reference: str, blocks: List[tuple]
) -> Tuple[float, float, float]:
    identity, _ = alignment_identity(query, reference, blocks)
    q_cov = alignment_coverage(len(query), blocks)
    ref_aligned = sum(e - s for _, _, s, e in blocks)
    r_cov = ref_aligned / len(reference) if reference else 0.0
    return identity, q_cov, r_cov
