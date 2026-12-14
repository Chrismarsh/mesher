"""Improve raster locality without changing the faces assigned to any CHM rank."""

import numpy as np

from .mesh_store import BATCH_SIZE, batches


def _hilbert_table():
    """Encode four Hilbert steps at a time to limit passes over large arrays.

    Each step consumes one bit per axis and appends a base-four quadrant.
    The remaining square may have its axes exchanged (orientation bit 0),
    reflected through its centre (bit 1), or both. Keep those two bits above
    the resulting byte so the next lookup can continue in that orientation.
    """
    table = np.empty(4 * 16 * 16, dtype=np.uint32)
    for index in range(len(table)):
        orientation = index >> 8
        distance = 0
        for bit in range(3, -1, -1):
            x, y = (index >> (bit + 4)) & 1, (index >> bit) & 1
            if orientation & 1:
                x, y = y, x
            if orientation & 2:
                x, y = 1 - x, 1 - y
            # Visit lower left, upper left, upper right, lower right. The
            # first and last quadrants turn to meet the next one end to end.
            distance = 4 * distance + ((3 * x) ^ y)
            if not y:
                orientation ^= 1 + 2 * x
        table[index] = (orientation << 8) | distance
    return table


_HILBERT_TABLE = _hilbert_table()


def _hilbert_keys(x, y):
    """Map unsigned 32-bit XY grid coordinates to unsigned 64-bit distances."""
    keys = np.zeros(len(x), dtype=np.uint64)
    orientation = 0
    for bit in range(28, -1, -4):
        step = _HILBERT_TABLE[orientation | (((x >> bit) & 15) << 4) | ((y >> bit) & 15)]
        keys <<= 8
        keys |= step & 255
        orientation = step & 0x300
    return keys


def hilbert_order(vertices, elements, order, counts):
    """Sort a validated METIS new-to-original face order in place, within ranks.

    Use one square for the whole mesh so XY distances retain their aspect
    ratio and neither MPI workers nor batch boundaries affect the keys.
    Only XY enters the calculation. Changes to sampled heights leave face
    IDs unchanged. Equal keys retain their original METIS order.
    """
    if len(order) == len(counts):
        return  # One face per rank.
    xy = np.asarray(vertices)[:, :2]
    lower = xy.min(axis=0).astype(np.float64)
    upper = xy.max(axis=0).astype(np.float64)
    # A pair of finite coordinates can have an overflowing difference.
    # Scale by a power of two in that case, before translating to the origin.
    shrink = max(np.abs(lower).max(), np.abs(upper).max()) > np.finfo(float).max / 2
    if shrink:
        lower *= 0.5
        upper *= 0.5
    width = np.max(upper - lower)
    if width == 0:
        return

    # Give small partitions a shared vectorized key pass. Large partitions
    # still need a single sort across the whole rank, even when their
    # triangle coordinates are loaded in several bounded batches.
    ends = np.cumsum(counts, dtype=np.int64)
    first = lo = 0
    while lo < len(order):
        last = np.searchsorted(ends, min(lo + BATCH_SIZE, len(order)))
        hi = int(ends[last])
        rows = order[lo:hi]
        keys = np.empty(len(rows), dtype=np.uint64)
        for start, stop in batches(len(rows)):
            points = np.asarray(xy[elements[rows[start:stop]]], dtype=np.float64)
            # Translate before averaging to preserve small differences at
            # large projected coordinates. Clamp the far edge of the square.
            if shrink:
                points *= 0.5
            points -= lower
            points /= width
            centres = points.mean(axis=1)
            grid = np.clip(centres * 2**32, 0, 2**32 - 1).astype(np.uint32)
            keys[start:stop] = _hilbert_keys(*grid.T)
        if first == last:
            indices = np.argsort(keys, kind='stable')
        else:
            rank = np.repeat(np.arange(first, last + 1), counts[first:last + 1])
            indices = np.lexsort((keys, rank))
        rows[:] = rows[indices]
        first, lo = last + 1, hi
