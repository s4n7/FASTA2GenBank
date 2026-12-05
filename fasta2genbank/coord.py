"""Coordinate projection utilities.

Internal representation: 0-based half-open intervals ``(start, end)``.
Export representation (NCBI table2asn): 1-based inclusive ``(start+1, end)``.

Functions here project query-sequence intervals onto a reference (and back) using
alignment intervals produced by BLAST or a simple local alignment.

Alignment blocks and orientation
--------------------------------
A block ``(q0, q1, r0, r1)`` is a gap-free run: ``q1 - q0 == r1 - r0`` and
query base ``q0 + x`` pairs with reference base ``r0 + x``.  That is only true
in the *oriented query frame*, i.e. the query as given for a forward match, or
its reverse complement for a reverse match.  ``MatchResult.aligned_blocks``
stores reverse-orientation blocks in the *original* query frame instead (the
query interval is mirrored; the pairing is antiparallel).  Use
``reverse_complement_blocks`` to convert between the two frames; it is its own
inverse.
"""

from __future__ import annotations

from typing import List, Optional, Tuple

Interval = Tuple[int, int]  # 0-based half-open
AlignedBlock = Tuple[int, int, int, int]  # (q0, q1, r0, r1)


def to_export(interval: Interval) -> Tuple[int, int]:
    """Convert 0-based half-open to 1-based inclusive (NCBI export format)."""
    start, end = interval
    return (start + 1, end)


def to_internal(interval: Tuple[int, int]) -> Interval:
    """Convert 1-based inclusive to 0-based half-open."""
    start, end = interval
    return (start - 1, end)


def project_query_to_reference(
    q_interval: Interval,
    blocks: List[AlignedBlock],
) -> List[Interval]:
    """Project a query interval onto reference coordinates via alignment blocks.

    Returns a list of reference 0-based half-open intervals covering the query
    interval. Gaps in the query interval that are not aligned are dropped.
    """
    q0, q1 = q_interval
    out: List[Interval] = []
    for bq0, bq1, br0, br1 in blocks:
        # overlap between query interval and block
        lo = max(q0, bq0)
        hi = min(q1, bq1)
        if lo < hi:
            # offset within the aligned block
            off_lo = lo - bq0
            off_hi = hi - bq0
            out.append((br0 + off_lo, br0 + off_hi))
    # merge overlapping / adjacent
    return _merge(out)


def project_reference_to_query(
    r_interval: Interval,
    blocks: List[AlignedBlock],
) -> List[Interval]:
    """Project a reference interval onto query coordinates via alignment blocks."""
    r0, r1 = r_interval
    out: List[Interval] = []
    for bq0, bq1, br0, br1 in blocks:
        lo = max(r0, br0)
        hi = min(r1, br1)
        if lo < hi:
            off_lo = lo - br0
            off_hi = hi - br0
            out.append((bq0 + off_lo, bq0 + off_hi))
    return _merge(out)


def _merge(intervals: List[Interval]) -> List[Interval]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(a, b) for a, b in merged]


def clip_to_sequence(interval: Interval, length: int) -> Interval:
    """Clip an interval to [0, length)."""
    start, end = interval
    return (max(0, min(start, length)), max(0, min(end, length)))


def flip_interval(interval: Interval, length: int) -> Interval:
    """Mirror a 0-based half-open interval across a sequence of *length*.

    Converts between a sequence and its reverse complement:
    ``(s, e) -> (length - e, length - s)``.  Applying it twice is the identity.
    """
    start, end = interval
    return (length - end, length - start)


def reverse_complement_blocks(
    blocks: List[AlignedBlock], query_length: int
) -> List[AlignedBlock]:
    """Convert blocks between the original and reverse-complement query frames.

    Only the query interval is mirrored; reference coordinates are unchanged.
    The result is sorted by query start.  The operation is an involution.
    """
    flipped = [(query_length - q1, query_length - q0, r0, r1) for q0, q1, r0, r1 in blocks]
    return sorted(flipped, key=lambda block: (block[0], block[2]))


def normalize_blocks(blocks: List[AlignedBlock]) -> List[AlignedBlock]:
    """Return gap-free blocks sorted by query start with no query overlap.

    Seed-based alignment may emit blocks whose query intervals overlap by a few
    bases; a query base must not be paired with two reference bases.  The later
    block is trimmed (start moved forward on both axes, preserving its
    diagonal) and dropped if nothing remains.
    """
    out: List[AlignedBlock] = []
    for q0, q1, r0, r1 in sorted(blocks, key=lambda block: (block[0], block[2])):
        if out and q0 < out[-1][1]:
            trim = out[-1][1] - q0
            if trim >= (q1 - q0) or trim >= (r1 - r0):
                continue
            q0, r0 = q0 + trim, r0 + trim
        out.append((q0, q1, r0, r1))
    return out


def validate_blocks(
    blocks: List[AlignedBlock],
    query_length: Optional[int] = None,
    reference_length: Optional[int] = None,
) -> List[str]:
    """Return problems that make *blocks* unusable for projection (empty if OK)."""
    errors: List[str] = []
    previous_q_end = 0
    for index, block in enumerate(blocks):
        try:
            q0, q1, r0, r1 = (int(value) for value in block)
        except (TypeError, ValueError):
            errors.append(f"Block {index} is not four integers: {block!r}.")
            continue
        if q1 <= q0 or r1 <= r0:
            errors.append(f"Block {index} has a non-positive span: {block!r}.")
            continue
        if (q1 - q0) != (r1 - r0):
            errors.append(f"Block {index} is not gap-free (query span {q1 - q0} != reference span {r1 - r0}).")
        if q0 < 0 or r0 < 0:
            errors.append(f"Block {index} has a negative coordinate: {block!r}.")
        if query_length is not None and q1 > query_length:
            errors.append(f"Block {index} extends past the query (end {q1} > length {query_length}).")
        if reference_length is not None and r1 > reference_length:
            errors.append(f"Block {index} extends past the reference (end {r1} > length {reference_length}).")
        if q0 < previous_q_end:
            errors.append(f"Block {index} overlaps the previous block on the query.")
        previous_q_end = max(previous_q_end, q1)
    return errors
