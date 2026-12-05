import os
import unittest

import numpy as np
from shapely.geometry import LineString, Polygon, box

from mesher.mesher_utls import disk_merge, mpi_remesh
from mesher.mesher_utls.geometric_seam import CircumdiskScreen
import test_remesh_tolerances as terrain


class GeometricSelectionTests(unittest.TestCase):
    def test_translated_circumdisks_respect_rotated_cut_ownership_and_roundoff(self):
        for axis in (0, 1):
            # First triangle is clear. The second disk is exactly tangent
            # to the seam (right triangle with circle centre (-5,0), r=5).
            # The third straddles the ownership cut; the fourth is nearly flat.
            points = np.array([
                [[-3., 0.], [-2., 0.], [-3., 1.]],
                [[-10., 0.], [-5., -5.], [-5., 5.]],
                [[-2., 0.], [-1., 1.], [1., 0.]],
                [[-8., 0.], [-6., 1.], [-4., 2. + 1e-9]],
                [[-25., 0.], [-24., 0.], [-25., 1.]],
            ])
            offset = [-1208258., 423462.]
            xy = (points if axis == 0 else points[:, :, ::-1]) + offset
            core = np.array([-100., -100., 100., 100.])
            core[axis+2] = 0.
            core += offset*2
            domain = box(*np.add([-100., -100., 100., 100.], offset*2))
            faces = np.arange(xy.size//2).reshape(-1, 3)
            width = mpi_remesh._retain_mask(xy.reshape(-1, 2), faces, core, axis, offset[axis], 20.)
            screen = CircumdiskScreen(domain, [])
            screened = mpi_remesh._retain_mask(xy.reshape(-1, 2), faces, core, axis, offset[axis], 20., screen)
            np.testing.assert_array_equal(width, [False, False, False, False, True])
            np.testing.assert_array_equal(screened, [True, False, False, False, True])
            self.assertEqual(screen.faces_preserved, 1)

    def test_physical_hole_and_crossing_stream_protect_original_band(self):
        points = np.array([[[-5., 0.], [-4., 0.], [-5., 1.]]])
        source = box(-10., -10., 10., 10.)
        self.assertTrue(CircumdiskScreen(source, []).clear_of_seam(points, 0, 0.)[0])
        stream = LineString([(-6., .5), (0., .5)])
        # Hole lies outside the triangle but still inside its circumdisk envelope.
        hole = box(-4.25, .72, -4.23, .74)
        self.assertFalse(Polygon(points[0]).intersects(hole))
        for domain, constraints in ((source, [stream]), (source.difference(hole), [])):
            self.assertFalse(CircumdiskScreen(domain, constraints).clear_of_seam(points, 0, 0.)[0])


@unittest.skipUnless(os.environ.get('MESHER_TEST_EXE'), 'Set MESHER_TEST_EXE for the native comparison')
class NativeGeometricSelectionTests(unittest.TestCase):
    # Share the projected synthetic mountain, stream crossing and independent
    # GDAL residual/topology checks used by the full tolerance sweep.
    setUp = terrain.RemeshToleranceTests.setUp

    def test_geometric_and_fixed_bands_on_identical_overlapping_tiles(self):
        x0, y0, x1, y1 = self.domain.bounds
        bounds = ([x0, y0, x0+612, y1], [x0+612, y0, x1, y1])
        for tolerance in terrain.TOLERANCES_M:
            with self.subTest(tolerance_m=tolerance):
                opts = dict(self.options, max_tolerance=tolerance)
                sources = []
                for i, core in enumerate(bounds):
                    tile = mpi_remesh.tile_domain(self.domain, core, opts['remesh_band_width'])
                    v, t = mpi_remesh.remesh_domain(tile, self.streams, opts, self.work)
                    path = self.work/f'tile-{i}.npz'
                    np.savez(path, verts=v, tris=t)
                    sources.append(path)
                for enabled in (False, True):
                    out = self.work/'merged.npz'
                    report = disk_merge.merge_disk_cavity(sources[0], bounds[0], sources[1], bounds[1],
                        self.domain, self.streams, dict(opts, remesh_geometric_seam=enabled), out)
                    with np.load(out) as mesh:
                        terrain.RemeshToleranceTests.check_mesh(self, mesh['verts'], mesh['tris'], tolerance)
                    if enabled:
                        extra = report['geometric_seam_faces_preserved_initially']
                        if tolerance in (20, 30):
                            self.assertGreater(extra, 0)
                    else:
                        self.assertNotIn('geometric_seam_faces_preserved_initially', report)
