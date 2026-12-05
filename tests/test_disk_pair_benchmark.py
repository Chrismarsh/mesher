"""Guard the benchmark's reconstruction of parent criteria and input identity."""
import json
from pathlib import Path
import tempfile
import types
import unittest

import numpy as np

from benchmark_disk_pair import archived_task
from mesher.mesher_utls import mpi_remesh, mpi_resume


class PairReplayTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.args = types.SimpleNamespace(backend='/solver', plan=root/'dem_mpi_checkpoint.json',
                                          left=root/'left.npz', right=root/'right.npz')
        self.dem = root/'terrain.tif'
        domain = root/'buffered_dem.shp'
        params = [root/'slope.tif', root/'landcover.tif']
        paths = [self.dem, domain, *params]
        for path in paths:
            path.write_text(path.name)
        self.criteria = ['--area', '80', '--min-area', '2.0', '--error-metric', 'rmse',
                         '--raster', str(self.dem), '--tolerance', '30', '--weight', '0.4',
                         '--weight-threshold', '0.7', '--raster', str(params[0]), '--tolerance', '0.5',
                         '--weight', '0.1', '--category-raster', str(params[1]), '--category-frac', '0.8',
                         '--weight', '0.5']
        recipe = dict(sources=dict(boundary=[None,None,True,0,False,0]), parameters={},
                      criteria=self.criteria, band_width=13, constraints=[],
                      prepared={str(p): [p.stat().st_size,p.stat().st_mtime_ns] for p in paths})
        plan = mpi_resume.start_plan(self.args.plan, None, recipe, [1,2], False)
        for output in (self.args.left, self.args.right):
            staged = root/'candidate.npz'
            np.savez(staged, verts=np.zeros((3,3)), tris=np.array([[0,1,2]]))
            mpi_resume.publish(staged, output.with_suffix(''), {}, {'checkpoint_run':plan['run_id']})

    def test_preserves_category_tolerances_and_weights(self):
        task = archived_task(self.args)
        self.assertEqual(mpi_remesh._mesher_arguments(task)[1:], self.criteria)

    def test_changed_dem_rejects_archived_replay(self):
        self.dem.write_text('new raster input')
        with self.assertRaisesRegex(ValueError, 'Prepared input has changed'):
            archived_task(self.args)

    def test_different_parent_generation_rejected(self):
        path = self.args.right.with_suffix('.json')
        marker = json.loads(path.read_text())
        marker['checkpoint']['run'] = 'different'
        path.write_text(json.dumps(marker))
        with self.assertRaisesRegex(ValueError, 'Input archive differs'):
            archived_task(self.args)
