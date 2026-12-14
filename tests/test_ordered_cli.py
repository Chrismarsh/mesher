"""Exercise the same completed MPI mesh across two parameterization jobs."""

import ctypes.util
import importlib.util
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from mesher.hilbert import hilbert_order
from mesher.mesh_topology import build_neighbours


@unittest.skipUnless(all(importlib.util.find_spec(pkg) for pkg in
                         ('osgeo', 'mpi4py', 'exactextract', 'h5py', 'metis'))
                     and (os.environ.get('METIS_DLL') or ctypes.util.find_library('metis'))
                     and shutil.which('mpirun') and shutil.which('gdal-config'),
                     'requires the Mesher CLI, METIS, MPI and HDF5')
class OrderedCliTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / 'out'
        work = self.out / 'dem'
        work.mkdir(parents=True)
        self.raster('dem.tif', np.ones((6, 6)))

        # Split each of the central 4x4 pixels into two faces. Group the halves
        # separately so source order is deliberately unlike a spatial traversal.
        self.xy = np.array([[500001+x, 6500001+y] for y in range(5) for x in range(5)], dtype=float)
        cells = [5*y+x for y in range(4) for x in range(4)]
        self.faces = np.array([[i, i+1, i+6] for i in cells] + [[i, i+6, i+5] for i in cells])
        np.savez(work / 'dem_mpi_tile_0.npz', verts=self.xy, tris=self.faces)
        (work / 'dem_mpi_tile_0.json').write_text('{"merge_method":"remesh"}')
        (work / 'dem_mpi_layout.json').write_text(json.dumps(
            dict(version=1, rows=1, cols=1, final_npz='dem_mpi_tile_0.npz')))

    def raster(self, name, values):
        from osgeo import gdal, osr
        osr.UseExceptions()
        crs = osr.SpatialReference()
        crs.ImportFromEPSG(32608)
        ds = gdal.GetDriverByName('GTiff').Create(str(self.root / name), 6, 6, 1, gdal.GDT_Float32)
        ds.SetGeoTransform((500000, 1, 0, 6500006, 0, -1))
        ds.SetProjection(crs.ExportToWkt())
        ds.GetRasterBand(1).WriteArray(values)
        ds.GetRasterBand(1).SetNoDataValue(-9999)
        ds = None

    def parameterize(self, workers):
        import h5py
        pixels = np.arange(36).reshape(6, 6) + 100 * workers
        self.raster('snow.tif', pixels)
        writers = workers if os.environ.get('MESHER_TEST_MPI_HDF5') else 1
        launcher = 'mpirun -n {nworkers} ' + shlex.quote(sys.executable)
        config = self.root / f'run_{workers}.py'
        config.write_text(f"""dem_filename = 'dem.tif'
max_area = 10
mpi_mesh = True
reuse_mesh = True
user_output_dir = 'out'
write_shp = write_vtu = False
write_text = write_hdf5 = True
hdf5_partition_ranks = 2
hdf5_nworkers = {writers}
MPI_nworkers = {workers}
mpi_parameter_batch_size = 3
MPI_exec_str = {launcher!r}

def trace_snow(value):
    from mpi4py import MPI
    with open(f'visits-{workers}-{{MPI.COMM_WORLD.rank}}', 'a') as log:
        print(value, file=log)
    return value

parameter_files = dict(snow=dict(file='snow.tif', method='mean', classifier=trace_snow))
""")
        env = os.environ.copy()
        env['PYTHONPATH'] = os.pathsep.join(str(Path(entry).resolve()) for entry in sys.path)
        result = subprocess.run([sys.executable, '-m', 'mesher.mesher_cli', str(config)],
                                cwd=self.root, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

        # Raster rows start at the north edge. Mesh rows start at the south.
        snow = np.tile(pixels[1:5, 1:5][::-1].ravel(), 2)
        ids = np.arange(len(self.faces))
        with h5py.File(self.out / 'dem_mpi_param.h5') as params:
            source_ids = params['parameters/id'][:]
            np.testing.assert_array_equal(np.sort(source_ids), ids)
            order = source_ids.astype(int)
            np.testing.assert_allclose(params['parameters/snow'][:], snow[order])
        with h5py.File(self.out / 'dem_mpi_mesh.h5') as mesh:
            g = mesh['mesh']
            sizes = g['local_sizes'][:]
            self.assertEqual(len(sizes), 2)
            self.assertTrue(np.all(sizes > 0))
            self.assertEqual(sizes.sum(), len(self.faces))
            np.testing.assert_array_equal(g['cell_global_id'][:], ids)
            np.testing.assert_array_equal(g['elem'][:], self.faces[order])
            np.testing.assert_array_equal(g['neighbor'][:], build_neighbours(self.faces[order], len(self.xy)))

        # Correctly ordered output alone would also pass if the writer moved
        # the rows. Check the actual raster traversal on the parameter workers.
        visits = [np.loadtxt(self.root / f'visits-{workers}-{i}') for i in range(workers)]
        np.testing.assert_allclose(np.concatenate(visits), snow[order])

        # Text clients still look up parameter rows by the original mesh index.
        legacy = json.loads((self.out / 'dem_mpi.mesh').read_text())['mesh']
        params = json.loads((self.out / 'dem_mpi.param').read_text())
        np.testing.assert_array_equal(legacy['elem'], self.faces)
        np.testing.assert_array_equal(legacy['neigh'], build_neighbours(self.faces, len(self.xy)))
        np.testing.assert_array_equal(params['id'], ids)
        np.testing.assert_allclose(params['snow'], snow)
        return result.stdout, order, sizes

    def test_cached_order_survives_new_raster_and_worker_count(self):
        first, order, sizes = self.parameterize(1)
        second, reused, reused_sizes = self.parameterize(2)
        # METIS labels can vary by installation. Each rank must still follow
        # the same Hilbert traversal restricted to its own faces.
        traversal = np.arange(len(self.faces))
        hilbert_order(self.xy, self.faces, traversal, [len(self.faces)])
        distance = np.argsort(traversal)
        for block in np.split(order, np.cumsum(sizes)[:-1]):
            self.assertTrue(np.all(np.diff(distance[block]) > 0))
        np.testing.assert_array_equal(reused, order)
        np.testing.assert_array_equal(reused_sizes, sizes)
        self.assertNotIn('Reusing cached face order', first)
        self.assertIn('Reusing cached face order', second)
        self.assertLess(second.index('Reusing cached face order'), second.index('Computing parameters'))
