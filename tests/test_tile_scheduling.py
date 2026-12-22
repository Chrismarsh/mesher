"""Exercise the tile queue with uneven work and nonconsecutive resume IDs."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import cloudpickle
from mesher.mesher_utls import MPI_mesh_tiles as tiles


def _mpi_worker(path):
    # Exercise the actual scheduler and marker protocol without needing a
    # particular DEM to keep a selected rank busy longer than its peers.
    rank = tiles.MPI.COMM_WORLD.rank

    def mesh(args):
        # Exclusive creation also catches assigning one tile twice.
        with open(args['owner'], 'x') as stream:
            stream.write(str(rank))
        if args['fail']:
            raise RuntimeError(f'deliberate tile failure on rank {rank}')
        if args['wait_for']:
            deadline = time.monotonic() + 15
            while not Path(args['wait_for']).exists():
                if time.monotonic() > deadline:
                    raise RuntimeError('a slow tile blocked the queue')
                time.sleep(0.01)

    tiles.mesh_tile = mesh
    tiles.main(path, 'False', '2')


class TileSchedulingTests(unittest.TestCase):
    def test_single_rank_and_surplus_ranks_need_no_messages(self):
        tasks = [dict(tile_id=i) for i in (1, 9, 13)]
        for size in (1, 3, 5):
            with self.subTest(size=size), patch.object(tiles, 'mesh_tile') as mesh:
                for rank in range(size):
                    tiles._schedule_tiles(tasks, SimpleNamespace(size=size, rank=rank))
                self.assertEqual([args[0] for args, _ in mesh.call_args_list], tasks)

    def run_workers(self, slow=None, failure=None):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        root = Path(work.name)
        tasks = [dict(tile_id=i, owner=str(root / f'{i}.owner'), wait_for=None, fail=False,
                      _mpi_progress_file=str(root / f'{i}.done')) for i in (2, 4, 11, 13, 25, 32, 33)]
        if slow is not None:
            # Hold the first tile until all spare work has been assigned and
            # completed. A static split or a blocked scheduler would deadlock.
            tasks[slow]['wait_for'] = tasks[-1]['_mpi_progress_file']
        if failure is not None:
            tasks[failure]['fail'] = True
        path = root / 'tasks.pickle'
        path.write_bytes(cloudpickle.dumps(tasks))
        env = dict(os.environ, MPI4PY_RC_THREAD_LEVEL='funneled')
        env['PYTHONPATH'] = os.pathsep.join(str(Path(p).resolve()) for p in sys.path)
        result = subprocess.run(['mpirun', '-n', '2', sys.executable, str(Path(__file__).resolve()),
                                 '--worker', str(path)], env=env, text=True, capture_output=True, timeout=35)
        return result, tasks

    @unittest.skipUnless(shutil.which('mpirun'), 'requires MPI')
    def test_available_rank_claims_remaining_tiles_even_if_rank_zero_is_busy(self):
        for slow in (0, 1):
            with self.subTest(slow=slow):
                result, tasks = self.run_workers(slow=slow)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertTrue(all(Path(task['_mpi_progress_file']).exists() for task in tasks))
                owners = [int(Path(task['owner']).read_text()) for task in tasks]
                self.assertEqual(owners, [0, 1] + [1-slow] * (len(tasks)-2))

    @unittest.skipUnless(shutil.which('mpirun'), 'requires MPI')
    def test_failure_on_either_rank_terminates_the_queue(self):
        for failure in (0, 1):
            with self.subTest(failure=failure):
                result, tasks = self.run_workers(failure=failure)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f'deliberate tile failure on rank {failure}', result.stdout + result.stderr)
                self.assertFalse(Path(tasks[failure]['_mpi_progress_file']).exists())


if __name__ == '__main__':
    if sys.argv[1:2] == ['--worker']:
        _mpi_worker(sys.argv[2])
    else:
        unittest.main()
