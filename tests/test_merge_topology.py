"""Topology is reusable only for the geometry that produced its face IDs."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np

from mesher.mesher_utls import merge_topology, mpi_resume


class MergeTopologyTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.work = Path(scratch.name)
        self.mesh = self.work/'tile.npz'
        self.vertices = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
        self.faces = np.array([[0, 1, 2], [0, 2, 3]])
        np.savez(self.mesh, verts=self.vertices, tris=self.faces)

    def read(self, directory, enabled=True, retry=None):
        with self.mesh.open('rb') as mesh:
            return merge_topology.input_topology(mesh, self.mesh, self.vertices, self.faces,
                                                 self.work/directory, enabled, retry)

    def prepare(self, label):
        directory = self.work / label
        directory.mkdir()
        with self.mesh.open('rb') as archive:
            return merge_topology.prepared_neighbours(archive, self.vertices, self.faces, directory)

    def test_final_preparation_reuses_only_the_matching_graph(self):
        result = self.prepare('legacy')
        self.assertIsInstance(result, np.memmap)
        self.assertEqual(result.dtype, np.int64)
        expected = np.array([[-1, 1, -1], [-1, -1, 0]])
        np.testing.assert_array_equal(result, expected)
        with patch.object(merge_topology, 'build_neighbours', side_effect=AssertionError('unexpected sort')):
            np.testing.assert_array_equal(self.prepare('hit'), expected)

        self.faces = self.faces[:, [1, 2, 0]]
        np.savez(self.mesh, verts=self.vertices, tris=self.faces)
        expected = expected[:, [1, 2, 0]]
        np.testing.assert_array_equal(self.prepare('changed'), expected)
        merge_topology.topology_path(self.mesh).write_bytes(b'interrupted')
        np.testing.assert_array_equal(self.prepare('damaged'), expected)

    def test_final_preparation_checks_opposite_slots_and_missing_links(self):
        # These archives have valid CRCs and geometry signatures. Reciprocal
        # IDs alone would accept both a wrong slot and a missing interior pair.
        for i, rows in enumerate(([[1,-1,-1], [-1,-1,0]], [[-1,-1,-1], [-1,-1,-1]],
                                  [[-1,1,-1], [-1,-1,-1]], [[-1,3,-1], [-1,-1,0]])):
            with self.subTest(rows=rows):
                bad = np.array(rows)
                merge_topology.save(merge_topology.topology_path(self.mesh), merge_topology.geometry_key(self.mesh),
                                    bad, (np.argwhere(bad < 0), 1.0))
                np.testing.assert_array_equal(self.prepare(f'bad-{i}'), [[-1,1,-1], [-1,-1,0]])

    def test_cached_parent_is_reused_and_replacement_geometry_invalidates_it(self):
        neighbours, summary, hit = self.read('initial')
        self.assertFalse(hit)
        np.testing.assert_array_equal(summary[0], np.argwhere(neighbours < 0))
        self.assertEqual(summary[1], 1.)
        merge_topology.save(merge_topology.topology_path(self.mesh), merge_topology.geometry_key(self.mesh),
                            neighbours, summary)
        with patch.object(merge_topology, 'build_neighbours', side_effect=AssertionError('unexpected edge sort')):
            loaded, (boundary, area), hit = self.read('reuse')
        self.assertTrue(hit)
        self.assertIsInstance(loaded, np.memmap)
        self.assertEqual(loaded.dtype, np.dtype('int32'))
        np.testing.assert_array_equal(loaded, neighbours)
        np.testing.assert_array_equal(boundary, summary[0])
        self.assertEqual(area, 1.)

        # A restarted parent may have identical bounds and counts, but the
        # neighbour across the same shared edge occupies a different slot.
        self.faces = self.faces[:, [1, 2, 0]]
        np.savez(self.mesh, verts=self.vertices, tris=self.faces)
        rebuilt, (boundary, _), hit = self.read('new-input')
        self.assertFalse(hit)
        self.assertFalse(np.array_equal(rebuilt, neighbours))
        np.testing.assert_array_equal(boundary, np.argwhere(rebuilt < 0))

    def test_legacy_retries_reuse_private_cache_and_rebuild_corrupt_payload(self):
        cache = self.work/'retry'/'input1-topology.npz'
        _, _, hit = self.read('old-parent', retry=cache)
        self.assertFalse(hit)
        self.assertFalse(merge_topology.topology_path(self.mesh).exists())
        self.assertTrue(self.read('old-retry', retry=cache)[2])

        # Change a payload byte while leaving the signature and ZIP directory
        # intact. A CRC failure must rebuild topology from the trusted geometry.
        with zipfile.ZipFile(cache) as archive:
            info = archive.getinfo('neighbours.npy')
            end = archive.getinfo('boundary.npy').header_offset
            self.assertGreater(end, info.header_offset + info.file_size)
        with cache.open('r+b') as stream:
            stream.seek(end - 1)
            old = stream.read(1)
            stream.seek(end - 1)
            stream.write(bytes([old[0] ^ 1]))
        self.assertFalse(self.read('recompute', retry=cache)[2])
        self.assertTrue(self.read('next-retry', retry=cache)[2])
        _, summary, hit = self.read('baseline', enabled=False, retry=cache)
        self.assertIsNone(summary)
        self.assertFalse(hit)

    def test_publish_preserves_geometry_archive_schema_and_sidecar(self):
        staged = self.work/'staged'
        staged.mkdir()
        source = staged/'tile.npz'
        # Production MPI tiles store XYZ for archive_info's canonical schema.
        np.savez(source, verts=np.column_stack((self.vertices, np.zeros(4))), tris=self.faces)
        neighbours, summary, _ = self.read('build')
        merge_topology.save(merge_topology.topology_path(source), merge_topology.geometry_key(source),
                            neighbours, summary)
        prefix = self.work/'published'
        mpi_resume.publish(source, str(prefix), {}, {'checkpoint_run': 'r'})
        key, count = mpi_resume.archive_info(prefix.with_suffix('.npz'))
        self.assertEqual(count, len(self.faces))
        self.assertEqual(json.loads(prefix.with_suffix('.json').read_text())['checkpoint']['archive'], key)
        with zipfile.ZipFile(merge_topology.topology_path(prefix.with_suffix('.npz'))) as sidecar:
            self.assertEqual(json.loads(sidecar.read('source.json'))['geometry'], key)

    def test_empty_archive_round_trip(self):
        self.vertices = np.empty((0, 3))
        self.faces = np.empty((0, 3), dtype=np.int64)
        np.savez(self.mesh, verts=self.vertices, tris=self.faces)
        cache = self.work/'empty-topology.npz'
        self.read('empty-load', retry=cache)
        neighbours, (edges, area), hit = self.read('empty-reuse', retry=cache)
        self.assertTrue(hit)
        self.assertEqual(neighbours.shape, (0, 3))
        self.assertEqual(edges.shape, (0, 2))
        self.assertEqual(area, 0.)
