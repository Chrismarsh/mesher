"""Compare incremental cut ownership against an independent full-mesh scan."""

import unittest
from unittest.mock import patch

import numpy as np
from shapely import polygons, union_all
from shapely.geometry import Polygon

from mesher.mesh_topology import build_neighbours
from mesher.mesher_utls import disk_frontier, disk_merge
from test_mpi_remesh import grid


class DiskFrontierTests(unittest.TestCase):
    def setUp(self):
        vertices, triangles = grid(0, 36, 0, 16)
        centres = vertices[triangles, :2].mean(axis=1)
        # Exercise both ring orientation and a physical hole in one tile.
        inside_hole = ((centres[:, 0] > 6) & (centres[:, 0] < 9)
                       & (centres[:, 1] > 6) & (centres[:, 1] < 9))
        triangles = triangles[~inside_hole].copy()
        triangles[::2] = triangles[::2, ::-1]
        neighbours = build_neighbours(triangles, len(vertices), vertices)
        self.mesh = vertices, triangles, neighbours
        self.centres = centres[~inside_hole]
        self.active = np.zeros(len(triangles), dtype=bool)
        self.summary = (np.argwhere(neighbours < 0),
                        disk_frontier.inactive_area(vertices, triangles, self.active))

    def test_retries_touch_only_changed_faces_and_preserve_holes(self):
        v, t, _ = self.mesh
        self.active[self.centres[:, 0] < 3] = True
        frontier = disk_frontier.DiskFrontier(*self.mesh, self.active, self.summary)
        # A second interior hole, a disconnected disk, and a final empty
        # disk exercise all transitions that can appear on a late merge.
        x, y = self.centres.T
        for mask in ((x > 11) & (x < 13) & (y > 4) & (y < 7),
                     (x > 18) & (x < 20), x < 18, x >= 0):
            rows = np.flatnonzero(mask & ~self.active)
            self.active[rows] = True
            with patch.object(disk_frontier, 'face_area_sum', wraps=disk_frontier.face_area_sum) as reads:
                frontier.activate(rows)
                coverage, cut, ids = disk_merge.inactive_coverage(*self.mesh, self.active, frontier)
            self.assertEqual(sum(len(call.args[1]) for call in reads.call_args_list), len(rows))
            ref, ref_cut, ref_ids = disk_merge.inactive_coverage(*self.mesh, self.active)
            self.assertEqual((cut, ids), (ref_cut, ref_ids))
            self.assertTrue(ref.equals(coverage))
            footprint = union_all(polygons(v[t[~self.active], :2])) if (~self.active).any() else Polygon()
            self.assertTrue(coverage.equals(footprint))
            self.assertEqual(frontier.selected_count, np.count_nonzero(self.active))
        self.assertEqual(frontier.area_rescans, 0)

    def test_rejected_trial_does_not_advance_cut(self):
        self.active[:] = self.centres[:, 0] < 5
        frontier = disk_frontier.DiskFrontier(*self.mesh, self.active, self.summary)
        cut = list(frontier.boundary())
        parents = [face for face, _, _, inside in cut if inside][:3]
        self.active[parents] = True
        self.assertEqual(set(frontier.boundary(parents)), set(disk_frontier.selected_boundary(*self.mesh, self.active)))
        self.active[parents] = False
        self.assertEqual(list(frontier.boundary()), cut)
        self.assertEqual(frontier.faces_added, 0)
        original = disk_merge.inactive_coverage(*self.mesh, self.active, frontier)
        with patch.object(disk_merge.remesh, 'polygonize', side_effect=AssertionError('untouched disk repolygonized')):
            self.assertIs(disk_merge.inactive_coverage(*self.mesh, self.active, frontier), original)

    def test_checked_area_resums_small_remainder_and_still_rejects_invalid_geometry(self):
        v, t, n = self.mesh
        self.active[:] = True
        self.active[0] = False
        frontier = disk_frontier.DiskFrontier(v, t, n, self.active, self.summary)
        # Model low-order bits lost subtracting a nearly domain-sized seam.
        frontier.area -= 1e-4
        polygon, _, _ = disk_merge.inactive_coverage(v, t, n, self.active, frontier)
        self.assertEqual(polygon.area, frontier.area)
        self.assertEqual(frontier.area_rescans, 1)
        # Dropping real frontier geometry must still fail the independent area check.
        frontier.slots.clear()
        frontier.coverage = None
        with self.assertRaisesRegex(disk_merge.remesh.PatchError, 'inconsistent boundary coverage'):
            disk_merge.inactive_coverage(v, t, n, self.active, frontier)


if __name__ == '__main__':
    unittest.main()
