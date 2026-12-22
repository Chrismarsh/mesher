"""Compare seam geometry against scalar edge extraction and general overlays."""

import unittest
from unittest.mock import patch

import numpy as np
import shapely
from shapely.errors import GEOSException
from shapely.geometry import box

from mesher.mesh_store import batches
from mesher.mesh_topology import build_neighbours
from mesher.mesher_utls import disk_frontier, disk_merge, mpi_remesh as remesh
from test_mpi_remesh import grid


class SeamCoverageTests(unittest.TestCase):
    def setUp(self):
        self.v, self.t = grid(0, 6, 0, 5)
        self.v[:, :2] += [-1.9e6, 3.7e6]
        self.t[::3] = self.t[::3, ::-1]
        self.n = build_neighbours(self.t, len(self.v), self.v)
        self.domain = box(*self.v[:, :2].min(axis=0), *self.v[:, :2].max(axis=0))

    def test_batched_edges_preserve_owner_slot_and_both_windings(self):
        active = np.arange(len(self.t)) % 7 == 2
        expected_disk, expected_retained = [], []
        for face, row in enumerate(self.t):
            p, q, r = self.v[row, :2]
            clockwise = (q[0]-p[0])*(r[1]-p[1]) < (q[1]-p[1])*(r[0]-p[0])
            for slot, other in enumerate(self.n[face]):
                ends = row[[(slot+1) % 3, (slot+2) % 3]]
                if other < 0:
                    expected_retained.append((face, self.v[ends, :2].tolist()))
                if active[face] or (other >= 0 and not active[other]):
                    continue
                if clockwise:
                    ends = ends[::-1]
                pair = tuple(map(tuple, self.v[ends, :2]))
                expected_disk.append((face, tuple(ends), pair, other >= 0))

        # Force several batch boundaries through the middle of a row of cells.
        def small_batches(n):
            return batches(n, 4)

        with patch.object(disk_frontier, 'batches', small_batches), patch.object(remesh, 'batches', small_batches):
            self.assertEqual(list(disk_frontier.selected_boundary(self.v, self.t, self.n, active)), expected_disk)
            edges = remesh._retained_boundary_edges(self.v, self.t, self.n)
            self.assertEqual([(f, xy.tolist()) for f, xy in edges], expected_retained)
            boundary = remesh._PhysicalBoundary(self.domain)
            owners = list(remesh._retained_interfaces(self.v, self.t, self.n, boundary))
            self.assertEqual(owners, [])
            footprint, cut, ids = disk_merge.inactive_coverage(self.v, self.t, self.n, active)
        self.assertTrue(footprint.equals(shapely.union_all(shapely.polygons(self.v[self.t[~active], :2]))))
        self.assertEqual(cut, {tuple(sorted(pair)): f for f, _, pair, internal in expected_disk if internal})
        self.assertEqual(ids, {i: xy for _, ends, pair, internal in expected_disk if internal
                               for i, xy in zip(ends, pair)})

    def test_old_geos_uses_general_union(self):
        with patch.object(shapely, 'geos_version', (3, 11, 0)), \
                patch.object(remesh, 'union_all', wraps=remesh.union_all) as overlay:
            n = remesh.validate_patch(self.v, self.t, self.domain)
        overlay.assert_called_once()
        np.testing.assert_array_equal(n, self.n)

    @unittest.skipUnless(hasattr(shapely, 'coverage_is_valid') and shapely.geos_version >= (3, 12, 0),
                         'Requires Shapely coverage validation')
    def test_validated_union_and_fallback(self):
        with patch.object(remesh, 'union_all', side_effect=AssertionError('unexpected overlay')):
            np.testing.assert_array_equal(remesh.validate_patch(self.v, self.t, self.domain), self.n)
        for result in (GEOSException('ambiguous'), box(0, 0, 6, 5)):
            # The translated rectangle has the correct area but the wrong footprint.
            with self.subTest(result=result), patch.object(shapely, 'coverage_union_all', side_effect=[result]), \
                    patch.object(remesh, 'union_all', wraps=remesh.union_all) as overlay:
                n = remesh.validate_patch(self.v, self.t, self.domain)
                overlay.assert_called_once()
                np.testing.assert_array_equal(n, self.n)

    def test_disconnected_overlap_cannot_be_cancelled_by_a_gap(self):
        # Replace one triangle by a duplicate of another with distinct IDs.
        # Both the total triangle area and the adjacency graph look plausible.
        vertices = np.vstack((self.v, self.v[self.t[0]]))
        faces = self.t.copy()
        faces[-1] = len(self.v) + np.arange(3)
        with patch.object(shapely, 'coverage_union_all', side_effect=AssertionError('invalid coverage')), \
                self.assertRaisesRegex(remesh.PatchError, 'overlap'):
            remesh.validate_patch(vertices, faces, self.domain)
