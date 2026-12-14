"""Check cache identity and the two directions of the CHM face map."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from mesher import face_order
from mesher.mesh_store import OriginalFaceColumn
from mesher.mesh_topology import build_neighbours


class FaceOrderTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        vertices = np.array([[x, y, 20.] for y in range(2) for x in range(4)])
        faces = np.array([[i, i+1, i+5] for i in range(3)] + [[i, i+5, i+4] for i in range(3)])
        self.mesh = dict(vertex=vertices, elem=faces, neigh=build_neighbours(faces, len(vertices)))
        # Interleaved labels and unequal sizes expose any cross-rank movement.
        self.grouped = np.array([1, 2, 4, 5, 0, 3])
        stub = patch('mesher.tools.meshpermutation.metis_face_order',
                     return_value=(np.array([4, 2]), self.grouped))
        self.metis = stub.start()
        self.addCleanup(stub.stop)

    def prepare(self):
        return face_order.get_face_order(self.mesh, 2, self.root)

    def test_global_graph_and_inverse(self):
        layout = self.prepare()
        self.metis.assert_called_once_with(self.mesh['neigh'], 2)
        self.assertEqual(layout.sizes, [4, 2])
        for indices in (layout.order, layout.inverse):
            self.assertIsInstance(indices, np.memmap)
            self.assertFalse(indices.flags.writeable)
        self.assertEqual(set(layout.order[:4]), set(self.grouped[:4]))
        self.assertEqual(set(layout.order[4:]), set(self.grouped[4:]))
        np.testing.assert_array_equal(layout.inverse[layout.order], np.arange(6))
        before = self.mesh['neigh'].copy()
        chm = face_order.ordered_mesh(self.mesh, layout, self.root)
        np.testing.assert_array_equal(chm['elem'], self.mesh['elem'][layout.order])
        np.testing.assert_array_equal(chm['neigh'], build_neighbours(chm['elem'], 8))
        np.testing.assert_array_equal(self.mesh['neigh'], before)
        column = OriginalFaceColumn(layout.order * 2., layout.inverse)
        self.assertEqual(column[2], 4.)
        np.testing.assert_array_equal(column[1:5], [2., 4., 6., 8.])

    def test_reuse_depends_only_on_geometry_graph_and_scheme(self):
        first = self.prepare()
        self.mesh['vertex'][:, 2] += 100
        with patch('mesher.face_order.hilbert_order', side_effect=AssertionError('unexpected resort')):
            np.testing.assert_array_equal(first.order, self.prepare().order)
        self.assertEqual(self.metis.call_count, 1)
        self.mesh['vertex'][0, 0] += .1
        self.prepare()
        # Cyclically rotate rows and opposite-edge slots separately to
        # verify that both arrays contribute to the fingerprint.
        self.mesh['elem'] = np.roll(self.mesh['elem'], 1, axis=1)
        self.prepare()
        self.mesh['neigh'] = np.roll(self.mesh['neigh'], 1, axis=1)
        self.prepare()
        with patch.object(face_order, '_ORDERING', 'future-version'):
            self.prepare()
            self.prepare()
        self.assertEqual(self.metis.call_count, 5)

    def test_partition_counts_have_independent_caches(self):
        first = self.prepare()
        self.metis.return_value = np.array([2, 2, 2]), self.grouped
        other = face_order.get_face_order(self.mesh, 3, self.root)
        self.assertEqual(other.sizes, [2, 2, 2])
        np.testing.assert_array_equal(first.order, self.prepare().order)
        self.assertEqual(self.metis.call_count, 2)

    def test_damaged_or_incomplete_entries_rebuild(self):
        directory = self.root / 'face-order-2'
        marker = directory / 'manifest.json'
        expected = self.prepare().order.copy()
        for damage in ('truncated', 'zip', 'sizes', 'order', 'inverse', 'missing', 'json'):
            with self.subTest(damage=damage):
                if damage == 'truncated':
                    (directory / 'order.npy').write_bytes(b'broken')
                elif damage == 'zip':
                    (directory / 'order.npy').write_bytes(b'PK\x03\x04')
                elif damage == 'sizes':
                    meta = json.loads(marker.read_text())
                    meta['sizes'] = [3, 3]  # Valid sum but a different rank boundary.
                    marker.write_text(json.dumps(meta))
                elif damage in ('order', 'inverse'):
                    rows = np.load(directory / (damage + '.npy'), mmap_mode='r+')
                    rows[0] = rows[1]
                    rows.flush()
                    del rows
                elif damage == 'missing':
                    (directory / 'inverse.npy').unlink()
                else:
                    marker.write_text('{')
                self.metis.reset_mock()
                np.testing.assert_array_equal(self.prepare().order, expected)
                self.prepare()
                self.metis.assert_called_once()

    def test_reject_invalid_size_without_running_metis(self):
        for n in (1, 7):
            with self.assertRaisesRegex(ValueError, 'hdf5_partition_ranks'):
                face_order.get_face_order(self.mesh, n, self.root)
        self.metis.assert_not_called()

    def test_restart_after_only_one_map_was_published(self):
        expected = self.prepare().order.copy()
        replace = os.replace

        def interrupted(source, target):
            if source.name == 'inverse.npy':
                raise OSError('interrupted before the inverse map was published')
            replace(source, target)

        # Change both the mesh fingerprint and the partition membership.
        # A retry with the original input will still match the old manifest
        # key, so only checking the maps can detect this mixed generation.
        self.mesh['vertex'][0, 0] += 0.25
        self.metis.return_value = np.array([4, 2]), np.arange(6)
        with patch('mesher.face_order.os.replace', side_effect=interrupted):
            with self.assertRaisesRegex(OSError, 'interrupted'):
                self.prepare()
        self.mesh['vertex'][0, 0] -= 0.25
        self.metis.return_value = np.array([4, 2]), self.grouped
        self.metis.reset_mock()
        np.testing.assert_array_equal(self.prepare().order, expected)
        self.metis.assert_called_once()
