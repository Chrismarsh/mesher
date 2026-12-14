import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from mesher import hilbert
from mesher.mesh_store import BATCH_SIZE


def triangles(xy, radius=0.125):
    """Give each centroid three private vertices, in a different order than XY."""
    points = np.asarray(xy)[:, None, :] + radius * np.array([[0, -2], [1, 1], [-1, 1]])
    vertices = points.reshape(-1, 2)
    return vertices, np.arange(len(vertices)).reshape(-1, 3)


class HilbertTests(unittest.TestCase):
    def test_known_curve(self):
        # Two levels expose both the reflected turn and the ordinary turn.
        xy = np.array([(0, 0), (1, 0), (1, 1), (0, 1), (0, 2), (0, 3), (1, 3), (1, 2),
                       (2, 2), (2, 3), (3, 3), (3, 2), (3, 1), (2, 1), (2, 0), (3, 0)],
                      dtype=np.uint32)
        np.testing.assert_array_equal(hilbert._hilbert_keys(*xy.T), np.arange(16))
        # The most significant two levels must have the same orientation.
        keys = hilbert._hilbert_keys(*(xy << 30).T)
        np.testing.assert_array_equal(keys >> 60, np.arange(16))

    def test_orientation_carries_between_bytes(self):
        # Independent bit-by-bit construction using explicit rotations of the
        # remaining coordinates. Include the far corner, whose key needs 64 bits.
        def reference(x, y):
            dist = 0
            for bit in range(31, -1, -1):
                right, top = (x >> bit) & 1, (y >> bit) & 1
                dist = dist * 4 + ((3 if right else 0) ^ top)
                if not top:
                    x, y = (~y, ~x) if right else (y, x)
            return dist

        rng = np.random.default_rng(51)
        xy = rng.integers(2**32, size=(1024, 2), dtype=np.uint32)
        xy[0] = (2**32 - 1, 0)
        expected = np.array([reference(int(x), int(y)) for x, y in xy], dtype=np.uint64)
        np.testing.assert_array_equal(hilbert._hilbert_keys(*xy.T), expected)

    def test_sort_only_within_partition(self):
        xy = [(0, 0), (0, 1), (1, 1), (1, 0)]
        vertices, elements = triangles(xy + xy + [(0, 1)])
        with tempfile.TemporaryDirectory() as work:
            # The persistent permutation is file-backed, not a list of face IDs.
            order = np.memmap(Path(work)/'order', mode='w+', dtype=np.int32, shape=(9,))
            order[:] = [2, 3, 1, 0, 8, 6, 4, 7, 5]
            hilbert.hilbert_order(vertices, elements, order, [4, 1, 4])
            np.testing.assert_array_equal(order, [0, 1, 2, 3, 8, 4, 5, 6, 7])

    def test_ties_and_singletons(self):
        vertices, elements = triangles([(0, 0)] * 5)
        order = np.array([1, 4, 2, 3, 0], dtype=np.int32)
        hilbert.hilbert_order(vertices, elements, order, [2, 3])
        np.testing.assert_array_equal(order, [1, 4, 2, 3, 0])
        vertices, elements = triangles([(0, 0), (0, 1), (1, 1), (1, 0), (2, 0)])
        hilbert.hilbert_order(vertices, elements, order, np.ones(5, dtype=int))
        np.testing.assert_array_equal(order, [1, 4, 2, 3, 0])

    def test_ignore_heights_and_large_offsets(self):
        # Offsets are representative of projected coordinates on the Canadian
        # domain. Millimetre-scale separations are still well resolved.
        xy = np.array([(0, 0), (0, 1), (1, 1), (1, 0)]) * 2**-10
        vertices, elements = triangles(xy, radius=2**-13)
        shifted = np.column_stack((vertices + [-1.9e6, 3.7e6], np.arange(12) * -1000))
        for points in [vertices, shifted]:
            order = np.array([2, 0, 3, 1], dtype=np.int32)
            hilbert.hilbert_order(points, elements, order, [4])
            np.testing.assert_array_equal(order, np.arange(4))

    def test_finite_coordinates_with_extreme_scales(self):
        xy = [(-1, -1), (-1, 1), (1, 1), (1, -1)]
        vertices, elements = triangles(xy)
        for scale in [1e-290, 1e308]:
            order = np.array([2, 0, 3, 1], dtype=np.int32)
            with np.errstate(all='raise'):
                hilbert.hilbert_order(vertices * scale, elements, order, [4])
            np.testing.assert_array_equal(order, np.arange(4))

    def test_partition_larger_than_batch(self):
        # No face can move to another rank, and the largest rank must be
        # sorted end to end rather than in independent sorted runs.
        counts = [BATCH_SIZE + 131, 20, 80]
        rng = np.random.default_rng(67)
        xy = rng.random((sum(counts), 2))
        vertices, elements = triangles(xy, radius=2**-14)
        order = rng.permutation(len(elements)).astype(np.int32)
        original = order.copy()
        with patch.object(hilbert, '_hilbert_keys', wraps=hilbert._hilbert_keys) as compute:
            hilbert.hilbert_order(vertices, elements, order, counts)
        self.assertTrue(all(len(args[0]) <= BATCH_SIZE for args, _ in compute.call_args_list))
        # Reconstruct distances from known centroids in the global square.
        low = vertices.min(axis=0)
        width = (vertices.max(axis=0) - low).max()
        grid = ((xy - low) / width * 2**32).astype(np.uint32)
        keys = hilbert._hilbert_keys(*grid.T)
        for part in np.split(original, np.cumsum(counts)[:-1]):
            part[:] = part[np.argsort(keys[part], kind='stable')]
        np.testing.assert_array_equal(order, original)
