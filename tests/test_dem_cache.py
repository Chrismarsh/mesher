"""The mesh may be unchanged even when the projection inputs have changed."""
import os
from pathlib import Path
import tempfile
import unittest

from osgeo import gdal

from mesher.mesher_utls import dem_cache


class ProjectedDEMTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        self.marker = root / 'dem_projected.json'
        self.source = root / 'terrain.tif'
        self.outputs = [root / 'dem_projected.tif', root / 'dem_projected_0.tif']
        for path in [self.source, *self.outputs]:
            dataset = gdal.GetDriverByName('GTiff').Create(str(path), 4, 4, 1, gdal.GDT_Float32)
            dataset.SetGeoTransform((0, 1, 0, 4, 0, -1))
            dataset.GetRasterBand(1).Fill(10)
            dataset = None
        inner = root / 'inner.vrt'
        outer = root / 'outer.vrt'
        gdal.Translate(str(inner), str(self.source), format='VRT')
        gdal.Translate(str(outer), str(inner), format='VRT')
        self.options = dict(dem=outer, cutline=None, extent=None, wkt='projection',
                            fill=False, smooth=True, iterations=1, scale=2.)
        dem_cache.publish(self.marker, dem_cache.recipe(**self.options), self.outputs)

    def hit(self, **changes):
        key = dem_cache.recipe(**dict(self.options, **changes))
        return dem_cache.reusable(self.marker, key, self.outputs)

    def test_invalidates_on_input_and_recipe_changes(self):
        self.assertTrue(self.hit())
        for changes in (dict(fill=True), dict(smooth=False), dict(scale=3.), dict(iterations=2),
                        dict(wkt='other'), dict(extent=[0, 0, 4, 4]), dict(dem=self.source)):
            with self.subTest(changes=changes):
                self.assertFalse(self.hit(**changes))
        stat = self.source.stat()
        os.utime(self.source, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000000))
        self.assertFalse(self.hit())

    def test_changed_cutline_invalidates_an_unchanged_dem(self):
        clip = self.source.with_name('clip.geojson')
        clip.write_text('{"type":"Polygon","coordinates":[[[0,0],[4,0],[4,4],[0,0]]]}')
        self.options['cutline'] = clip
        dem_cache.publish(self.marker, dem_cache.recipe(**self.options), self.outputs)
        self.assertTrue(self.hit())
        clip.write_text('{"type":"Polygon","coordinates":[[[0,0],[4,0],[4,3.5],[0,0]]]}')
        self.assertFalse(self.hit())

    def test_partial_warp_and_damaged_metadata_are_misses(self):
        self.assertTrue(self.hit())
        manifest = self.marker.read_bytes()
        self.marker.write_bytes(b'{')
        self.assertFalse(self.hit())
        self.marker.write_bytes(manifest)
        self.outputs[0].write_bytes(b'interrupted')
        self.assertFalse(self.hit())

    def test_missing_grid_or_virtual_input_cannot_authorize_reuse(self):
        self.outputs[1].unlink()
        self.assertFalse(self.hit())
        self.assertIsNone(dem_cache.recipe(**dict(self.options, dem='/vsimem/absent.tif')))
