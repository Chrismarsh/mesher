import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from osgeo import gdal
from shapely.geometry import LineString, Polygon

from mesher.mesher_utls import disk_merge, mpi_remesh


@unittest.skipUnless(os.environ.get('MESHER_TEST_EXE'), 'Set MESHER_TEST_EXE')
class FixedVertexRepairTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.dem = str(self.root / 'dem.tif')
        ds = gdal.GetDriverByName('GTiff').Create(self.dem, 32, 32, 1, gdal.GDT_Float64)
        ds.SetGeoTransform((3.9, .1, 0, 6.1, 0, -.1))
        ds.GetRasterBand(1).Fill(0)
        ds = None
        self.options = dict(mesher_path=os.environ['MESHER_TEST_EXE'], dem_path=self.dem,
                            max_area=2, min_area=.01, max_tolerance=.1, errormetric='rmse',
                            remesh_fixed_vertex_repair=True)
        # A disk triangle with a 45 degree corner split at this midpoint has
        # an 18.4 degree child. Freeing its diagonal to the adjacent triangle
        # allows all three children to pass the same angle rule.
        self.v = np.array([[4,4,0], [5,4,0], [5,5,0], [4,5,0], [6,4.5,0]])
        self.t = np.array([[0,1,2], [0,2,3], [1,4,2]])
        self.seam_v = np.vstack((self.v[[1,4,2]], (5,4.5,0)))
        self.seam_t = np.array([[0,1,3], [3,1,2]])
        self.edge = ((5.,4.), (5.,5.))

    def try_repair(self, constraints=(), **overrides):
        n = mpi_remesh.build_neighbours(self.t, len(self.v), self.v)
        mask = np.array([False, False, True])
        keys, ids = disk_merge.boundary_index(self.seam_v, self.seam_t)
        stats = {}
        result = disk_merge.subdivide_disk_interface(
            [(self.v, self.t, n), (self.v[:0], self.t[:0], n[:0])],
            [mask, mask[:0]], [[0], []], [{self.edge}, set()], self.seam_v, self.seam_t,
            ids, keys, dict(self.options, **overrides), self.root, frontiers=(None, None),
            constraints=constraints, stats=stats)
        np.testing.assert_array_equal(mask, [False, False, True])
        return result, stats

    def test_neighbour_diagonal_allows_fixed_split_without_new_vertices(self):
        baseline, _ = self.try_repair(remesh_fixed_vertex_repair=False)
        self.assertIsNone(baseline)
        result, stats = self.try_repair()
        v, t, accepted, missing = result[:4]
        self.assertEqual(accepted, [[0, 1], []])
        self.assertEqual(missing, [set(), set()])
        self.assertEqual(stats['fixed_vertex_pairs_tested'], 1)
        self.assertEqual(stats['fixed_vertex_pairs_accepted'], 1)
        self.assertEqual(set(map(tuple, v)), set(map(tuple, self.v)) | {(5., 4.5, 0.)})
        self.assertEqual(len(t), 5)
        mpi_remesh.validate_patch(v, t, Polygon(self.v[[0,1,4,2,3], :2]))

    def test_protected_diagonal_and_limits_fall_back_to_cavity(self):
        stream = LineString(self.v[[0,2], :2])
        result, stats = self.try_repair([stream])
        self.assertIsNone(result)
        self.assertEqual(stats['fixed_vertex_pairs_tested'], 0)
        for limits in (dict(max_area=.35), dict(remesh_max_active_faces=4),
                       dict(remesh_max_vertices=4)):
            with self.subTest(limits=limits):
                result, _ = self.try_repair(**limits)
                self.assertIsNone(result)

    def test_overlapping_disk_parents_do_not_form_a_repair_region(self):
        from mesher.mesher_utls.fixed_vertex_repair import _pair_record
        # These faces share two vertex IDs, but their interiors are on the
        # same side of that edge. Using their outline would lose mesh area.
        v = self.v.copy()
        v[3, :2] = [4.75, 4.5]
        record = _pair_record(v, self.t, 0, 1, 1, set(), {}, None)
        self.assertIsNone(record)

    def test_native_terrain_tolerance_can_reject_the_proposed_diagonal(self):
        # Corners stay flat while raster pixels inside the quadrilateral rise.
        # A reconnect based only on XY / shape would still accept this patch.
        ds = gdal.Open(self.dem, gdal.GA_Update)
        ds.GetRasterBand(1).WriteArray(np.full((2, 2), 40.), 5, 15)
        ds = None
        result, stats = self.try_repair()
        self.assertIsNone(result)
        self.assertEqual(stats['fixed_vertex_pairs_tested'], 1)
        result, _ = self.try_repair(max_tolerance=100.)
        self.assertIsNotNone(result)

    def test_disk_merge_reconnects_in_one_attempt(self):
        # Use the same two archived grid inputs for both runs. Inject a seam
        # split after the first genuine cavity solve to exercise the join.
        from test_disk_merge import DiskMergeTests
        case = DiskMergeTests()
        case.setUp()
        self.addCleanup(case.doCleanups)
        native = mpi_remesh.merge_cavity
        for enabled, attempts in ((False, 2), (True, 1)):
            with self.subTest(enabled=enabled):
                split_points = []
                def split_once(*args, **kwargs):
                    v, t, report = native(*args, **kwargs)
                    if not split_points:
                        v, t, point = case.split_vertical_cut(v, t, .5)
                        self.assertIsNotNone(point)
                        split_points.append(point)
                    return v, t, report
                with patch.object(mpi_remesh, 'merge_cavity', side_effect=split_once):
                    report = case.merge(remesh_fixed_vertex_repair=enabled)
                self.assertEqual(report['seam_attempts'], attempts)
                self.assertEqual(report.get('fixed_vertex_pairs_accepted', 0), int(enabled))
                case.assert_valid()
