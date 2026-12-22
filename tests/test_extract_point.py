import unittest
from unittest.mock import patch

import numpy as np
from osgeo import gdal

from mesher.mesher_cli import build_mesh_from_arrays, extract_point, _repair_elevations, _sample_elevations
from mesher.mesh_topology import MeshTopologyError, audit_mesh


class ExtractPointTests(unittest.TestCase):
    def test_block_sampling_is_identical_to_scalar_on_edges_and_holes(self):
        raster = gdal.GetDriverByName('MEM').Create('', 47, 19, 1, gdal.GDT_Float32)
        raster.SetGeoTransform((-1900000, 10, 0, 3700000, 0, -25))
        band = raster.GetRasterBand(1)
        band.SetNoDataValue(-9999.)
        rng = np.random.default_rng(231)
        pixels = rng.normal(size=(19, 47)).astype('f4')
        pixels[3:7, 8:11] = -9999.
        pixels[0, 1] = np.nan
        band.WriteArray(pixels)
        coords = rng.uniform([0., 0.], [47., 19.], (500, 2))
        coords = np.vstack((coords, [[-1.2, 6], [-.8, 3], [-4, -3], [47, 19],
                                     [47.9, 19.5], [48.5, 20.5], [1, 0], [9, 4], [10, 5]]))
        xy = coords * [10., -25.] + [-1900000., 3700000.]
        expected = [extract_point(raster, *point) for point in xy]
        with patch.object(band, 'ReadAsArray', wraps=band.ReadAsArray) as read:
            np.testing.assert_equal(_sample_elevations(raster, band, xy), expected)
            self.assertLessEqual(read.call_count, raster.RasterYSize)
        with patch.object(band, 'ReadAsArray', side_effect=RuntimeError('failed block')):
            np.testing.assert_equal(_sample_elevations(raster, band, xy), expected)
        np.testing.assert_equal(_sample_elevations(raster, band, xy[-9:-8]), expected[-9:-8])

    def test_sparse_repair_preserves_propagation_across_batches(self):
        vertices = np.zeros((7, 3))
        vertices[:, 2] = [1, 3, 4, np.nan, np.nan, 10, np.nan]
        faces = np.array([[0, 1, 2], [0, 1, 3], [0, 3, 4], [4, 5, 6]])
        invalid = np.isnan(vertices[:, 2])
        with patch('mesher.mesher_cli.batches', return_value=[(0, 2), (2, 4)]):
            _repair_elevations(vertices, faces, invalid, False)
        np.testing.assert_array_equal(vertices[:, 2], [1, 3, 4, 2, 1.5, 10, 5.75])

    # Place vertices on DEM edges and near missing samples to exercise height recovery at the
    # boundary.
    def test_dem_vertices_and_nodata_fallback(self):
        nodata = -9999.0
        raster = gdal.GetDriverByName('MEM').Create('', 3, 3, 1, gdal.GDT_Float32)
        raster.SetGeoTransform((0, 1, 0, 3, 0, -1))
        band = raster.GetRasterBand(1)
        band.SetNoDataValue(nodata)
        band.WriteArray(np.array([[1, 2, 3], [4, nodata, 6], [7, 8, 9]], dtype='f4'))

        # One pixel west still has neighbours. Farther west the entire window is outside.
        self.assertEqual(extract_point(raster, -1.5, 1.5), 4.0)
        self.assertEqual(extract_point(raster, -3.5, 1.5), nodata)
        self.assertEqual(extract_point(raster, 1.5, 1.5), 5.0)  # NoData inside the DEM
        self.assertEqual(extract_point(raster, 1.5, 2.5), 2.0)
        self.assertEqual(extract_point(raster, 3, 0), 9.0)  # bottom-right boundary

        # MPI mesh assembly can then repair an unsampled vertex from its triangle.
        vertices = [(-3.5, 1.5), (1.5, 2.5), (2.5, 2.5)]
        mesh = build_mesh_from_arrays(vertices, [(0, 1, 2)], raster, band, None, True, False)
        self.assertEqual([v[2] for v in mesh['mesh']['vertex']], [2.5, 2.0, 3.0])
        np.testing.assert_array_equal(mesh['mesh']['neigh'], [[-1, -1, -1]])

    # Rebuild neighbours during array preparation and check both faces on the shared edge before
    # CHM consumes them.
    def test_mpi_array_export_includes_reciprocal_neighbours(self):
        raster = gdal.GetDriverByName('MEM').Create('', 3, 3, 1, gdal.GDT_Float32)
        raster.SetGeoTransform((0, 1, 0, 3, 0, -1))
        band = raster.GetRasterBand(1)
        band.SetNoDataValue(-9999)
        band.Fill(10)
        vertices = [(0.5, 0.5), (1.5, 0.5), (1.5, 1.5), (0.5, 1.5)]
        mesh = build_mesh_from_arrays(vertices, [(0, 1, 2), (0, 2, 3)], raster, band, None, True, False)
        np.testing.assert_array_equal(mesh['mesh']['neigh'], [[-1, 1, -1], [-1, -1, 0]])
        self.assertEqual(mesh['mesh']['nelem'], 2)
        np.testing.assert_array_equal(mesh['mesh']['elem'], [[0, 1, 2], [0, 2, 3]])
        np.testing.assert_array_equal(np.asarray(mesh['mesh']['vertex'])[:, :2], vertices)
        self.assertTrue(audit_mesh(mesh)[0]['valid'])

    # A T-junction is a connectivity error. It should be detected while the original arrays can
    # still be inspected and before DEM sampling.
    def test_hanging_nodes_rejected_before_sampling_without_modifying_inputs(self):
        vertices = np.array([[0, 0], [1, 0], [1, 1], [1, .5], [2, .5]], dtype=float)
        triangles = np.array([[0, 1, 2], [4, 3, 1], [4, 2, 3]])
        self.assert_export_rejects(vertices, triangles, 'Hanging boundary nodes')

    # Equal coordinates with distinct vertex IDs leave an unwelded seam even when the rendered
    # triangles appear to touch.
    def test_coincident_boundary_vertices_rejected_before_sampling(self):
        vertices = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]], dtype=float)
        triangles = np.array([[0, 1, 2], [4, 2, 3]])
        self.assert_export_rejects(vertices, triangles, 'Coincident boundary vertices')

    # Give array preparation invalid geometry and verify it fails at topology validation while
    # preserving its inputs.
    def assert_export_rejects(self, vertices, triangles, message):
        original_v, original_t = vertices.copy(), triangles.copy()
        with patch('mesher.mesher_cli._sample_elevations') as sample:
            with self.assertRaisesRegex(MeshTopologyError, message):
                build_mesh_from_arrays(vertices, triangles, None, None, None, True, False)
            sample.assert_not_called()
        np.testing.assert_array_equal(vertices, original_v)
        np.testing.assert_array_equal(triangles, original_t)
