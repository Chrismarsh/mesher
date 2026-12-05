"""Keep validated terrain while independent defects use the existing tile-pair ranks."""
import json
import os
import shutil
import sys
import unittest
from unittest.mock import patch

from mpi4py import MPI
import numpy as np
from shapely.geometry import LineString, MultiPolygon, box, mapping

from mesher.mesher_utls import mpi_remesh as remesh
from mesher.mesher_utls import parallel_cavity as parallel
import test_mpi_remesh as fixtures
import test_remesh_tolerances as terrain


class RetainedGroupingTests(unittest.TestCase):
    def test_shared_owner_neighbourhood_and_precision_contact_are_one_job(self):
        # Nearby cavities across one vertex (or a subprecision slit) cannot
        # independently claim the surrounding retained faces on their retries.
        x = 1900000.
        parts = [box(x+i, 0, x+i+1, 1) for i in (0, 3, 6, 9)]
        parts[3] = box(np.nextafter(x+7, np.inf), 0, x+8, 1)
        domain = MultiPolygon(parts)
        edges = [LineString(list(p.exterior.coords)[:2]) for p in parts]
        retained = np.array([[0,1,2], [2,3,4], [5,6,7], [8,9,10]])
        groups = parallel._retained_groups(domain, edges, np.arange(4), retained)
        self.assertEqual([{i for i, _ in edges} for _, edges in groups], [{0,1}, {2,3}])
        # An interface spanning the void cannot be clipped into two plausible
        # pieces. Route the original geometry to the existing recovery logic.
        bridge = LineString([(x, .5), (x+4, .5)])
        self.assertEqual(parallel._retained_groups(domain, [bridge], [0], retained), [])


@unittest.skipUnless(os.environ.get('MESHER_TEST_EXE'), 'Set MESHER_TEST_EXE to the native mesher')
class RetainedRepairTeamTests(unittest.TestCase):
    def setUp(self):
        self.fixture = fixtures.CgalCavityTests()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.root = self.fixture.work
        self.options = dict(self.fixture.options, _cavity_cache=self.root/'pieces', max_area=.8)
        self.team = parallel.CavityTeam(MPI.COMM_SELF, self.options)
        self.options['_cavity_team'] = self.team
        self.domain = MultiPolygon([box(0,0,4,4), box(8,0,12,4)])
        # Reversed orientations and interleaved IDs catch accidental reliance
        # on component order or on the coordinate ordering of slab cuts.
        self.edges = [LineString([(12,4),(12,0)]), LineString([(0,0),(0,4)])]
        self.owners = [0,1]
        self.retained = np.arange(6).reshape(2,3)
        self.streams = [LineString([(-1,2),(13,2)])]

    def solve(self):
        return parallel.solve_retained(self.domain, self.streams, self.options, self.edges, self.owners,
                                       self.retained, 'test')

    def test_global_edge_ids_survive_native_splits_and_cached_reordering(self):
        first = self.solve()
        self.assertEqual(first.stats['parallel_retained_groups'], 2)
        remesh.validate_patch(*first, self.domain, self.streams)
        self.edges.reverse()
        self.owners.reverse()
        with patch.object(remesh, 'remesh_domain', side_effect=AssertionError('unnecessary native replay')):
            result = self.solve()
        self.assertEqual(result.stats['retained_group_cache_hits'], 2)
        for record in result.interfaces:
            xy = result[0][record['vertices'], :2]
            self.assertGreater(len(xy), 2)
            np.testing.assert_array_equal(xy[[0,-1]], np.asarray(self.edges[record['id']].coords))
        self.assertEqual([r['id'] for r in result.interfaces], [0,1])
        self.assertEqual(len(result[1]), len(first[1]))

    def test_error_translates_only_failed_local_ids_and_caches_other_group(self):
        native = remesh.remesh_domain
        def fail_first_component(domain, *args, **kwargs):
            if domain.bounds[0] == 0:
                raise remesh.PatchPrecisionError([0], 1e-8)
            return native(domain, *args, **kwargs)
        with patch.object(remesh, 'remesh_domain', side_effect=fail_first_component):
            with self.assertRaises(remesh.PatchPrecisionError) as err:
                self.solve()
        self.assertEqual(list(err.exception.interface_ids), [1])
        recovered = self.solve()
        self.assertEqual(recovered.stats['retained_group_solves'], 1)
        self.assertEqual(recovered.stats['retained_group_cache_hits'], 1)

    def test_native_angle_witness_translates_retained_ids_and_preserves_physical_sector(self):
        # Component one gets local edge zero, but its west boundary is global
        # edge one. The streams from its southwest corner form two acute
        # sectors; only the first is editable by releasing a retained face.
        self.streams = [LineString([(0, 0), (.4, 4)]), LineString([(0, 0), (.8, 4)])]
        with self.assertRaises(remesh.PatchQualityError) as err:
            self.solve()
        faces = err.exception.failures
        source = box(-4, -4, 16, 8)
        self.assertIn([1], [face.get('input_interface_ids') for face in faces])
        self.assertIn([], [face.get('input_interface_ids') for face in faces])
        self.assertEqual(remesh._quality_interface_faces(self.edges, self.owners, faces, source).tolist(), [1])
        editable = [face for face in faces if face.get('input_interface_ids')]
        physical = [face for face in faces if face.get('input_interface_ids') == []]
        self.assertIsNone(remesh._physical_sector(editable, source, self.streams))
        self.assertEqual(remesh._physical_sector(physical, source, self.streams)[0], [0, 0])

    def test_native_groups_preserve_terrain_tolerance_and_stream(self):
        mountain = terrain.RemeshToleranceTests()
        mountain.setUp()
        self.addCleanup(mountain.doCleanups)
        x, y, xmax, ymax = mountain.domain.bounds
        domain = MultiPolygon([box(x, y, x+525, ymax), box(x+610, y, xmax, ymax)])
        edges = [LineString([(x, y), (x, ymax)]), LineString([(xmax, ymax), (xmax, y)])]
        for tolerance in terrain.TOLERANCES_M:
            with self.subTest(tolerance=tolerance):
                opts = dict(mountain.options, max_tolerance=tolerance, _cavity_cache=mountain.work/str(tolerance))
                opts['_cavity_team'] = parallel.CavityTeam(MPI.COMM_SELF, opts)
                result = parallel.solve_retained(domain, mountain.streams, opts, edges, self.owners,
                                                 self.retained, 'test')
                self.assertEqual(result.stats['parallel_retained_groups'], 2)
                remesh.validate_patch(*result, domain, mountain.streams)
                errors = terrain.triangle_errors(*result, mountain.elevation, mountain.transform, mountain.srs,
                                                 mountain.options['min_area'])
                self.assertLessEqual(errors.max(), tolerance + 1e-7)

    @unittest.skipUnless(shutil.which('mpirun'), 'Requires MPI launcher')
    def test_mpi_merge_dispatches_retained_repair_without_artificial_cuts(self):
        from mesher.mesher_cli import run_mpi_merge_stage
        # The two islands cross the same original tile seam. Their artificial
        # cuts against retained triangles are well separated. A physical
        # stream runs through the entire first island, including both joins.
        domain = MultiPolygon([box(0,0,20,4), box(0,8,20,12)])
        stream = LineString([(0,2),(20,2)])
        path = self.root/'islands.geojson'
        path.write_text(json.dumps(mapping(domain)))
        water = self.root/'stream.geojson'
        water.write_text(json.dumps(mapping(stream)))
        task = dict(self.fixture.options, cavity_workers=2, cavity_target_faces=10000,
                    out_prefix=str(self.root/'merged'), constraints=[str(water)], outer_polygon_shp=str(path),
                    checkpoint_run='test', mesher_debug=False, remesh_affected_zone=False)
        for name, x in [('a',0),('b',10)]:
            arrays = [fixtures.grid(x, x+10, y, y+4) for y in (0,8)]
            v = np.vstack((arrays[0][0], arrays[1][0]))
            t = np.vstack((arrays[0][1], arrays[1][1]+len(arrays[0][0])))
            archive, meta = self.root/(name+'.npz'), self.root/(name+'.json')
            np.savez(archive, verts=v, tris=t)
            meta.write_text(json.dumps(dict(merge_method='remesh', core_bbox=[x,0,x+10,12],
                                            checkpoint={'generation': name})))
            task['tile_'+name] = dict(npz=str(archive), meta=str(meta))
        with patch.dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT='1', OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1'):
            run_mpi_merge_stage([task], 'mpirun --oversubscribe -n {nworkers} '+sys.executable, 2)
        report = json.loads((self.root/'merged.json').read_text())['remesh_report']
        self.assertTrue(any(a.get('retained_triangles', 0) and a.get('parallel_retained_groups') == 2
                            and a.get('retained_parallel_ranks') == 2 for a in report['attempt_stats']), report)
        self.assertGreater(report['original_triangles_retained'], 0)
        with np.load(self.root/'merged.npz') as mesh:
            remesh.validate_patch(mesh['verts'], mesh['tris'], domain, [stream])
