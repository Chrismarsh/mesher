"""Spatially ordered batches can share input pixels without changing coverage statistics."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import cloudpickle
import numpy as np
from osgeo import gdal, osr

from mesher.mesher_utls import MPI_do_parameterize as worker


class AdaptiveExtractionTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / 'values.tif'
        self.srs = osr.SpatialReference()
        self.srs.ImportFromEPSG(32608)
        self.gt = (500000, 10, 0, 6500000, 0, -5)
        ds = gdal.GetDriverByName('GTiff').Create(str(self.path), 600, 600, 1, gdal.GDT_Int16)
        ds.SetGeoTransform(self.gt)
        ds.SetProjection(self.srs.ExportToWkt())
        band = ds.GetRasterBand(1)
        values = np.arange(600 * 600).reshape(600, 600) % 7
        values[22:24, 18:20] = -9999
        band.WriteArray(values)
        band.SetNoDataValue(-9999)
        band.SetScale(0.5)
        band.SetOffset(-1)
        band.CreateMaskBand(0)
        mask = np.full(values.shape, 255, dtype=np.uint8)
        mask[26, 22:24] = 0
        band.GetMaskBand().WriteArray(mask)
        band = ds = None

    def extract(self, spatial, cells):
        # Each square contributes two triangles sharing a diagonal. The DEM
        # shape and transform deliberately disagree with the parameter grid.
        vertices, triangles = [], []
        for x, y, size in cells:
            i = len(vertices)
            for dx, dy in ((0, 0), (size, 0), (size, size), (0, size)):
                vertices.append([*gdal.ApplyGeoTransform(self.gt, x+dx, y+dy), 0])
            triangles.extend([(i, i+1, i+2), (i, i+2, i+3)])
        mesh = {'mesh': dict(vertex=np.asarray(vertices), elem=np.asarray(triangles), nelem=len(triangles))}
        files = {k: dict(filename=str(self.path), method=k) for k in ('mean', 'min', 'max', 'mode')}
        files['class'] = dict(files['mode'], classifier=cloudpickle.dumps(lambda z: 99 if np.isnan(z) else z+1))
        prep = dict(gt=(0, 1, 0, 2, 0, -1), RasterXSize=2, RasterYSize=2, srs_proj4=self.srs.ExportToProj4(),
                    is_geographic=False, spatial_batches=spatial, parameter_files=files, initial_conditions={})
        with patch.object(worker, '_read_valid_samples', wraps=worker._read_valid_samples) as read:
            rows = worker._parameterize_batch(prep, mesh, None, {})
        return rows, [args[1] for args, _ in read.call_args_list]

    def test_dense_batch_preserves_exact_values_and_reads_window_once(self):
        cells = [(x, y, 2) for x in range(18, 26, 2) for y in range(22, 30, 2)]
        expected, original_reads = self.extract(False, cells)
        rows, reads = self.extract(True, cells)
        np.testing.assert_equal(rows, expected)
        self.assertEqual(rows[0]['class'], 99)
        # exactextract may also probe the origin to identify the data type.
        self.assertEqual([r for r in reads if r[:2] != (0, 0)], [(18, 22, 8, 8)])
        self.assertLess(len(reads), len(original_reads))

    def test_non_compact_or_clipped_batch_keeps_feature_reads(self):
        for cells in ([(1, 1, 1), (50, 50, 1)], [(-1, 2, 4)], [(10, 10, 520)]):
            with self.subTest(cells=cells):
                expected, original_reads = self.extract(False, cells)
                rows, reads = self.extract(True, cells)
                np.testing.assert_equal(rows, expected)
                self.assertEqual(reads, original_reads)

    def test_request_straddling_window_keeps_all_requested_cells(self):
        source = worker._ValidRasterSource(str(self.path))
        expected = source.read_window(17, 21, 5, 5)
        x0, y1 = gdal.ApplyGeoTransform(self.gt, 18, 22)
        x1, y0 = gdal.ApplyGeoTransform(self.gt, 26, 30)
        source.cache_dense_window(x0, y0, x1, y1, (x1-x0)*(y1-y0))
        actual = source.read_window(17, 21, 5, 5)
        np.testing.assert_equal(actual.mask, expected.mask)
        np.testing.assert_equal(actual.data, expected.data)
