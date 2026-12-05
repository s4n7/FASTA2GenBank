"""Reference sequence matching with quality evaluation.

Matches a query sequence against candidate references using alignment quality
metrics (identity, coverage, orientation) rather than gene names.  This makes
annotation sequence-independent: any nucleotide sequence can be matched to a
reference database entry.

Coordinate convention of ``MatchResult.aligned_blocks``
-------------------------------------------------------
Blocks are ``(q0, q1, r0, r1)``, 0-based half-open, gap-free (equal spans).
``q0``/``q1`` are always in the *original query frame* (the sequence exactly as
supplied).  For ``orientation == "forward"`` query base ``q0 + x`` pairs with
reference base ``r0 + x``.  For ``orientation == "reverse"`` the pairing is
antiparallel: query base ``q0 + x`` pairs with the complement of reference base
``r1 - 1 - x``.  Use :func:`fasta2genbank.coord.reverse_complement_blocks` to
get blocks in the reverse-complement query frame, where the pairing is again
parallel.
"""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from Bio.Seq import Seq

from .coord import flip_interval, normalize_blocks, reverse_complement_blocks
from .sequences import align_by_seeds, align_naive, alignment_identity

# An alignment is "credible" evidence of an alternative orientation only if it
# is both accurate and not trivially small.
MIN_CREDIBLE_IDENTITY = 0.90
MIN_CREDIBLE_ALIGNED = 30
ORIENTATION_AMBIGUITY_RATIO = 0.5
# If bases that also match somewhere else amount to at least this fraction of
# the aligned query, the placement is ambiguous.
PLACEMENT_AMBIGUITY_RATIO = 0.5
# Repeat analysis is skipped above this size (annotation transfer is refused
# there anyway, see ``transfer.MAX_ALIGNMENT_LENGTH``).
MAX_ANALYSIS_LENGTH = 250_000
_MAX_KMER_POSITIONS = 64
_MIN_SEGMENT_HITS = 3


@dataclass
class MatchResult:
    """Result of matching a query against a single reference."""

    reference_accession: str
    reference_length: int
    query_coverage: float  # fraction of query covered by alignment blocks
    reference_coverage: float  # fraction of reference covered by query
    identity: float  # fraction of aligned bases identical
    orientation: str  # "forward", "reverse", "unknown"
    aligned_blocks: List[Tuple[int, int, int, int]]  # (q0, q1, r0, r1); see module docstring
    quality_score: float  # composite 0-1, higher is better
    # Ambiguity assessment.  ``ambiguous`` means the placement or orientation is
    # not uniquely supported, so annotations must not be transferred silently.
    ambiguous: bool = False
    ambiguity_reasons: List[str] = field(default_factory=list)
    # Query intervals (original query frame) that also match elsewhere in the
    # reference with comparable similarity.
    repetitive_query_intervals: List[Tuple[int, int]] = field(default_factory=list)


def _compute_identity(
    query: str,
    reference: str,
    blocks: List[Tuple[int, int, int, int]],
    reverse: bool = False,
) -> Tuple[float, int]:
    """Compute percent identity and total aligned length over blocks.

    Uses the same metric as the rest of the pipeline
    (:func:`fasta2genbank.sequences.alignment_identity`).  When ``reverse`` is
    True, query segments are reverse-complemented before comparison (for
    blocks expressed in the original query frame of a minus-strand match).
    """
    return alignment_identity(query, reference, blocks, reverse=reverse)


def _align_for_matching(
    query: str,
    reference: str,
) -> List[Tuple[int, int, int, int]]:
    """Align query to reference, retrying with sensitive params for short seqs.

    ``align_by_seeds`` uses ``min_span=30`` which rejects short queries.
    For sequences shorter than ~100 bp we retry with smaller k-mer and span
    thresholds so short but exact matches are still found.
    """
    blocks = align_naive(query, reference)
    if blocks:
        return blocks
    # Retry with more sensitive seeding for short sequences.
    if len(query) < 100 or len(reference) < 100:
        blocks = align_by_seeds(query, reference, k=8, min_hits=3, min_span=8)
        if blocks:
            return blocks
    return []


def _matched_bases(query: str, reference: str, blocks) -> Tuple[int, int, float]:
    """Return ``(matching_bases, aligned_bases, identity)`` for parallel blocks."""
    identity, aligned = alignment_identity(query, reference, blocks)
    return int(round(identity * aligned)), aligned, identity


def _merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    merged: List[List[int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(a, b) for a, b in merged]


def _non_acgt_prefix(seq: str) -> List[int]:
    counts = [0] * (len(seq) + 1)
    total = 0
    for index, base in enumerate(seq):
        if base not in "ACGT":
            total += 1
        counts[index + 1] = total
    return counts


def _runs(positions: List[int], k: int, min_span: int) -> List[Tuple[int, int]]:
    """Group ascending k-mer start positions into runs; keep substantial ones."""
    out: List[Tuple[int, int]] = []
    if not positions:
        return out
    start = prev = positions[0]
    count = 1
    for pos in positions[1:] + [None]:
        if pos is not None and pos - prev <= k:
            prev, count = pos, count + 1
            continue
        if count >= _MIN_SEGMENT_HITS and (prev + k - start) >= min_span:
            out.append((start, prev + k))
        if pos is not None:
            start = prev = pos
            count = 1
    return out


def _find_competing_placements(
    query: str,
    reference: str,
    blocks: List[Tuple[int, int, int, int]],
) -> List[Tuple[int, int]]:
    """Find query intervals whose exact k-mer matches also place elsewhere.

    ``blocks`` must be parallel (oriented query frame).  A query k-mer hit that
    is *not* on the primary alignment is a competing placement when either

    * the query base is aligned by the primary alignment but this hit lands on
      reference bases the primary alignment leaves unused (the reference holds
      another, equally good copy), or
    * the query base is *not* aligned by the primary alignment but this hit
      lands on reference bases the primary alignment already uses (the query
      carries an extra copy of a segment).

    A hit that lands on reference bases used by the primary alignment for other
    query bases is *not* competing: that is an ordinary paralog or tandem copy
    that the alignment accounts for on both sides.
    """
    n = len(query)
    k = min(12, max(8, n // 3))
    if not blocks or n < k + 8 or len(reference) < k:
        return []

    blocks_sorted = sorted(blocks)
    primary_q = _merge_intervals([(b[0], b[1]) for b in blocks_sorted])
    occupied_r = _merge_intervals([(b[2], b[3]) for b in blocks_sorted])
    pq_starts = [s for s, _ in primary_q]
    or_starts = [s for s, _ in occupied_r]
    block_q_starts = [b[0] for b in blocks_sorted]

    def covered(intervals, starts, pos: int) -> bool:
        idx = bisect_right(starts, pos) - 1
        return idx >= 0 and pos < intervals[idx][1]

    def on_primary(j: int, i: int) -> bool:
        idx = bisect_right(block_q_starts, j) - 1
        if idx < 0:
            return False
        q0, q1, r0, _ = blocks_sorted[idx]
        return j + k <= q1 and (i - r0) == (j - q0)

    bad_ref = _non_acgt_prefix(reference)
    bad_query = _non_acgt_prefix(query)
    index: Dict[str, List[int]] = {}
    for i in range(len(reference) - k + 1):
        if bad_ref[i + k] - bad_ref[i]:
            continue
        index.setdefault(reference[i : i + k], []).append(i)

    half = k // 2
    hits_by_diagonal: Dict[int, List[int]] = {}
    saturated: List[int] = []
    for j in range(n - k + 1):
        if bad_query[j + k] - bad_query[j]:
            continue
        positions = index.get(query[j : j + k])
        if not positions:
            continue
        q_in_primary = covered(primary_q, pq_starts, j + half)
        if len(positions) > _MAX_KMER_POSITIONS:
            if q_in_primary:
                saturated.append(j)  # too repetitive to place uniquely
            continue
        for i in positions:
            if on_primary(j, i):
                continue
            r_occupied = covered(occupied_r, or_starts, i + half)
            if q_in_primary != r_occupied:
                hits_by_diagonal.setdefault(i - j, []).append(j)

    min_span = min(20, n)
    intervals: List[Tuple[int, int]] = []
    for js in hits_by_diagonal.values():
        intervals.extend(_runs(js, k, min_span))
    intervals.extend(_runs(saturated, k, min_span))
    return _merge_intervals(intervals)


def match_query_to_reference(
    query: str,
    reference: str,
    reference_accession: str,
    reference_length: int,
) -> MatchResult:
    """Match *query* against *reference* and compute quality metrics.

    Both orientations are tried and the one with more *matching* bases wins
    (ties go to forward).  Counting matching rather than merely aligned bases
    matters: a forced alignment of an unrelated orientation can cover many bases
    in lots of tiny low-identity blocks and must not beat a clean true
    alignment.  Reverse blocks are remapped back to original query coordinates.
    The result also reports whether the placement is ambiguous (see
    ``MatchResult.ambiguous``).
    """
    q = query.upper().replace("U", "T")
    r = reference.upper().replace("U", "T")

    forward_blocks = normalize_blocks(_align_for_matching(q, r))
    rev_query = str(Seq(q).reverse_complement())
    reverse_blocks = normalize_blocks(_align_for_matching(rev_query, r))

    fwd_matches, fwd_aligned, fwd_identity = _matched_bases(q, r, forward_blocks)
    rev_matches, rev_aligned, rev_identity = _matched_bases(rev_query, r, reverse_blocks)

    use_reverse = bool(reverse_blocks) and rev_matches > fwd_matches
    if use_reverse:
        oriented_query, oriented_blocks = rev_query, reverse_blocks
        blocks = reverse_complement_blocks(reverse_blocks, len(q))
        orientation = "reverse"
        primary_matches = rev_matches
        alt_matches, alt_aligned, alt_identity = fwd_matches, fwd_aligned, fwd_identity
    else:
        oriented_query, oriented_blocks = q, forward_blocks
        blocks = forward_blocks
        orientation = "forward"
        primary_matches = fwd_matches
        alt_matches, alt_aligned, alt_identity = rev_matches, rev_aligned, rev_identity

    identity, aligned = _compute_identity(q, r, blocks, reverse=(orientation == "reverse"))
    query_coverage = aligned / len(q) if q else 0.0
    ref_aligned = sum(e - s for _, _, s, e in blocks)
    reference_coverage = ref_aligned / reference_length if reference_length else 0.0

    # A high score must not be obtained from a tiny exact fragment. Identity
    # and query coverage dominate; reference coverage is useful but should not
    # penalise a genuine short query matching a long chromosome.
    quality = 0.55 * query_coverage + 0.40 * identity + 0.05 * reference_coverage

    reasons: List[str] = []
    repetitive: List[Tuple[int, int]] = []
    if blocks:
        if (
            alt_identity >= MIN_CREDIBLE_IDENTITY
            and alt_aligned >= min(MIN_CREDIBLE_ALIGNED, len(q))
            and alt_matches >= ORIENTATION_AMBIGUITY_RATIO * primary_matches
        ):
            reasons.append(
                "The query aligns about equally well in both orientations "
                "(palindromic or inverted-repeat sequence), so strand cannot be assigned reliably."
            )
        if len(q) <= MAX_ANALYSIS_LENGTH and len(r) <= MAX_ANALYSIS_LENGTH:
            competing = _find_competing_placements(oriented_query, r, oriented_blocks)
            if competing:
                competing_bases = sum(e - s for s, e in competing)
                if aligned and competing_bases >= PLACEMENT_AMBIGUITY_RATIO * aligned:
                    reasons.append(
                        "The aligned region matches additional locations in the reference "
                        "(repeated reference sequence or a duplicated query segment), so its "
                        "placement is not unique."
                    )
                repetitive = sorted(
                    flip_interval(iv, len(q)) if use_reverse else iv for iv in competing
                )

    return MatchResult(
        reference_accession=reference_accession,
        reference_length=reference_length,
        query_coverage=query_coverage,
        reference_coverage=reference_coverage,
        identity=identity,
        orientation=orientation,
        aligned_blocks=blocks,
        quality_score=quality,
        ambiguous=bool(reasons),
        ambiguity_reasons=reasons,
        repetitive_query_intervals=repetitive,
    )


def rank_matches(results: List[MatchResult]) -> List[MatchResult]:
    """Return match results sorted by quality score descending."""
    return sorted(results, key=lambda m: m.quality_score, reverse=True)


def best_match(
    results: List[MatchResult],
    min_quality: float = 0.5,
) -> Optional[MatchResult]:
    """Return the highest-quality match above *min_quality*, else None."""
    ranked = rank_matches(results)
    if not ranked or ranked[0].quality_score < min_quality:
        return None
    return ranked[0]
