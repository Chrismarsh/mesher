"""Time an isolated Mesher archive-to-archive merge under the site's usual MPI launch.

Synthetic: mpirun -n 4 python tests/benchmark_disk_pair.py --synthetic
    --backend /path/to/meshercxx --work-dir /shared/new-directory
Long connected band: replace --synthetic with --long-seam 4096
    --target-faces 12288 --modes topology parallel
Archived: replace --synthetic with --plan FABDEM_mpi_checkpoint.json
    --left stage9_r1_c0.npz --right stage9_r1_c1.npz (actual filenames).
To replay a saved outer attempt, also pass --resume-from ORIGINAL_PAIR_PREFIX
and choose modes compatible with that checkpoint, e.g. --modes baseline topology.

The work directory must be new and shared by all ranks. Each mode gets its own
cache and mesh. JSON timings exclude fixture setup, checkpoint copying and the
post-run quality audit. Use an idle run or a snapshot of the archived pair.
Archived parents retain their original terrain criteria:
use the corresponding archives/plan for each tolerance and stream configuration.
"""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import threading
import time
import traceback

import numpy as np
from mpi4py import MPI
from osgeo import gdal, osr
from shapely.geometry import LineString, box, mapping

from mesher.mesh_store import batches, open_mesh_arrays
from mesher.mesher_utls import merge_topology, mpi_remesh as remesh, mpi_resume
from mesher.mesher_utls.MPI_mesh_tiles import mesh_tile
from mesher.mesher_utls.MPI_merge_tiles import cavity_cache_key, merge_tiles
from mesher.mesher_utls.parallel_cavity import CavityTeam

# Each individual experiment changes exactly one feature versus the baseline.
FEATURES = ('remesh_cache_topology', 'remesh_parallel_repairs',
            'remesh_geometric_seam', 'remesh_fixed_vertex_repair')
MODES = {'baseline': (), 'topology': FEATURES[:1], 'retained': FEATURES[1:2],
         'geometry': FEATURES[2:3], 'fixed': FEATURES[3:], 'combined': FEATURES,
         'parallel': FEATURES[:2]}


def archived_task(args):
    """Reconstruct native criteria from the recorded recipe, including weighted parameter rasters."""
    plan = mpi_resume.read_plan(args.plan, 'resume')
    recipe = plan['recipe']
    for filename, expected in recipe['prepared'].items():
        stat = Path(filename).stat()
        if expected != [stat.st_size, stat.st_mtime_ns]:
            raise ValueError(f'Prepared input has changed: {filename}')
    parser = argparse.ArgumentParser(add_help=False)
    for key in ('area', 'min-area', 'error-metric', 'weight-threshold'):
        parser.add_argument('--' + key)
    for key in ('raster', 'tolerance', 'weight', 'category-raster', 'category-frac'):
        parser.add_argument('--' + key, action='append', default=[])
    try:
        criteria = parser.parse_args(recipe['criteria'])
    except SystemExit as exc:
        # Propagate through the rank-0 error path if a newer Mesher adds flags.
        raise ValueError('Unrecognized criteria in archived recipe') from exc

    suffix = '_mpi_checkpoint.json'
    if not args.plan.name.endswith(suffix):
        raise ValueError(f'Expected a Mesher {suffix} file: {args.plan}')
    domain_name = args.plan.name[:-len(suffix)] + '.shp'
    _, _, simplify, _, no_buffer, _ = recipe['sources']['boundary']
    domain = args.plan.parent / (('buffered_' if simplify and not no_buffer else '') + domain_name)
    if str(domain.resolve()) not in recipe['prepared']:
        raise ValueError(f'Cannot identify prepared domain {domain} in this recipe')
    task = dict(mesher_path=args.backend, max_area=json.loads(criteria.area),
                min_area=json.loads(criteria.min_area), errormetric=criteria.error_metric,
                dem_path=criteria.raster[0], max_tolerance=json.loads(criteria.tolerance[0]),
                remesh_band_width=recipe['band_width'], checkpoint_run=plan['run_id'],
                constraints=recipe['constraints'], outer_polygon_shp=str(domain), parameter_files={})
    if criteria.weight:
        task.update(use_weights=True, topo_weight=json.loads(criteria.weight[0]),
                    weight_threshold=json.loads(criteria.weight_threshold))
    for i, (filename, tolerance) in enumerate(zip(criteria.raster[1:] + criteria.category_raster,
                                                 criteria.tolerance[1:] + criteria.category_frac)):
        record = dict(filename=filename, tolerance=json.loads(tolerance))
        if i >= len(criteria.raster) - 1:
            record['method'] = 'mode'
        if criteria.weight:
            record['weight'] = json.loads(criteria.weight[i+1])
        task['parameter_files'][str(i)] = record
    if remesh._mesher_arguments(task)[1:] != recipe['criteria']:
        raise ValueError('Recorded backend criteria did not round-trip')
    for side, path in (('tile_a', args.left), ('tile_b', args.right)):
        meta = path.with_suffix('.json')
        marker = json.loads(meta.read_text())['checkpoint']
        members, _ = mpi_resume.archive_info(path)
        if marker['run'] != plan['run_id'] or marker['archive'] != members:
            raise ValueError(f'Input archive differs from the recorded generation: {path}')
        task[side] = dict(npz=str(path.resolve()), meta=str(meta.resolve()))
    return task


def synthetic_task(directory, backend, tolerance):
    """Generate both parents at this tolerance, with a real constrained line crossing the cut."""
    directory.mkdir()
    x, y = -1817361., 3677022.
    domain = box(x, y, x+1350, y+1050)
    stream = LineString([(x, y+90), (x+1350, y+950)])
    for name, geometry in [('domain', domain), ('stream', stream)]:
        (directory / (name+'.geojson')).write_text(json.dumps(mapping(geometry)))
    transform = (x-51., 8., 0., y+1103., 0., -8.)
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(32608)
    row, col = np.indices((146, 184))
    elevation = 1700*np.exp(-((col-90)**2+(row-70)**2)/200.) + 42*np.exp(-((col-35)**2+(row-105)**2)/210.)
    dem = directory/'terrain.tif'
    with gdal.GetDriverByName('GTiff').Create(str(dem), 184, 146, 1, gdal.GDT_Float32) as ds:
        ds.SetGeoTransform(transform)
        ds.SetProjection(srs.ExportToWkt())
        ds.GetRasterBand(1).WriteArray(elevation)
    task = dict(dem_path=str(dem), mesher_path=backend, max_area=60000, min_area=1200,
                max_tolerance=tolerance, errormetric='rmse', remesh_band_width=150,
                checkpoint_run='fixture', constraints=[str(directory/'stream.geojson')],
                outer_polygon_shp=str(directory/'domain.geojson'))
    parents = {}
    for side, bounds in [('tile_a', (x,y,x+612,y+1050)), ('tile_b', (x+612,y,x+1350,y+1050))]:
        # Use the actual tile publisher. Modes can then be compared with
        # exactly the same input geometry and the same optional topology sidecar.
        mesh_tile(dict(task, base_dir=str(directory)+os.sep, tile_prefix=side, tile_bbox=bounds,
                       band_width=task['remesh_band_width']))
        prefix = directory/side
        parents[side] = dict(npz=str(prefix)+'.npz', meta=str(prefix)+'.json')
    task.update(parents)
    return task


def long_seam_task(directory, backend, rows):
    """Give the last pair an irregular, connected 100 m per row seam and two streams.

    A flat raster isolates geometry and scheduling from terrain complexity.
    Both input grids have known topology, as they would after an earlier
    merge. Perturb their interior rows so cuts must join oblique boundaries.
    """
    from benchmark_disk_frontier import grid
    directory.mkdir()
    cols = 14
    x, y = -1817000., 3520000.
    left, right, top = x-100*cols, x+100*cols, y+100*rows
    streams = [rows//3, 2*rows//3]
    path = directory/'domain.geojson'
    path.write_text(json.dumps(mapping(box(left, y, right, top))))
    constraints = []
    for row in streams:
        stream = directory/f'stream-{row}.geojson'
        stream.write_text(json.dumps(mapping(LineString([(left, y+100*row), (right, y+100*row)]))))
        constraints.append(str(stream))
    dem = directory/'flat.tif'
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(32608)
    with gdal.GetDriverByName('GTiff').Create(str(dem), 10*cols+4, 5*rows+4, 1, gdal.GDT_Float32) as ds:
        ds.SetGeoTransform((left-40, 20, 0, top+40, 0, -20))
        ds.SetProjection(srs.ExportToWkt())
        ds.GetRasterBand(1).Fill(20)
    task = dict(dem_path=str(dem), mesher_path=backend, max_area=6200, min_area=100,
                max_tolerance=30, errormetric='rmse', remesh_band_width=260,
                checkpoint_run='long-seam', constraints=constraints, outer_polygon_shp=str(path))
    v, t, neighbours = grid(directory, cols, rows)
    v[:, :2] = (v[:, :2]-v[0, :2])*100 + (left, y)
    row = (v[:, 1]-y)/100
    movable = ~np.isin(row, [0, rows, *streams])
    v[movable, 1] += 11*np.sin(row[movable]*.15 + v[movable, 0]/100)
    parents = {}
    for name, bounds in [('tile_a', [left,y,x,top]), ('tile_b', [x,y,right,top])]:
        staged = directory/'candidate.npz'
        np.savez(staged, verts=v, tris=t)
        merge_topology.save(merge_topology.topology_path(staged), merge_topology.geometry_key(staged),
                            neighbours, merge_topology.summarize(v, t, neighbours, directory))
        mpi_resume.publish(staged, directory/name, dict(core_bbox=bounds, merge_method='remesh'), task)
        parents[name] = dict(npz=str(directory/(name+'.npz')), meta=str(directory/(name+'.json')))
        v[:, 0] += 100*cols
    return dict(task, **parents)


def sample_pss(stop, peak):
    """On Linux sample each rank and its local child backends, without scanning other users' processes."""
    def read_tree(pid):
        proc = Path('/proc') / str(pid)
        try:
            children = (proc/'task'/str(pid)/'children').read_text().split()
        except OSError:
            # Restricted /proc mounts may still expose the rank's own PSS.
            children = []
        try:
            data = (proc/'smaps_rollup').read_text().splitlines()
            own = next(int(line.split()[1])*1024 for line in data if line.startswith('Pss:'))
        except (OSError, StopIteration):
            return 0
        return own + sum(read_tree(child) for child in children)
    while True:
        peak[0] = max(peak[0], read_tree(os.getpid()))
        if stop.wait(1.0):
            return


def quality(path, task, synthetic):
    """Archive-scale audit stays blockwise; run the independent DEM and stream checks on the fixture."""
    max_area, min_angle = 0., 180.
    with open_mesh_arrays(path, directory=path.parent) as (vertices, triangles):
        for lo, hi in batches(len(triangles)):
            xy = vertices[triangles[lo:hi], :2]
            for i in range(3):
                a, b = xy[:, (i+1)%3] - xy[:,i], xy[:, (i+2)%3] - xy[:,i]
                cross = np.abs(a[:,0]*b[:,1] - a[:,1]*b[:,0])
                min_angle = min(min_angle, np.rad2deg(np.arctan2(cross, (a*b).sum(axis=1))).min())
            max_area = max(max_area, cross.max()/2)
        result = dict(triangles=len(triangles), max_area=float(max_area),
                      min_angle_deg=float(min_angle) if len(triangles) else None)
        if synthetic:
            from test_remesh_tolerances import triangle_errors
            domain, streams = remesh.load_domain(task['outer_polygon_shp']), remesh.load_constraints(task['constraints'])
            remesh.validate_patch(vertices, triangles, domain, streams)
            with gdal.Open(task['dem_path']) as ds:
                errors = triangle_errors(vertices, triangles, ds.ReadAsArray(), ds.GetGeoTransform(),
                                         ds.GetSpatialRef(), task['min_area'])
            result['max_dem_rmse_m'] = float(errors.max())
            if (result['max_dem_rmse_m'] > task['max_tolerance']+1e-7 or max_area > task['max_area']*(1+1e-12)
                    or np.deg2rad(min_angle) < np.arcsin(np.sqrt(.125))-1e-12):
                raise AssertionError(f'Synthetic mesh failed quality checks: {result}')
        return result


def run_case(comm, directory, task, mode, args):
    """Use the same MPI communicator for every case. All accepted outputs are private to this case."""
    folder = directory/mode
    prefix = folder/'merged'
    options = dict(task, out_prefix=str(prefix), cavity_target_faces=args.target_faces,
                   _require_seam_retry=args.resume_from is not None,
                   remesh_max_attempts=args.attempts, remesh_max_active_faces=args.max_active_faces,
                   remesh_max_vertices=args.max_vertices,
                   **{flag: flag in MODES[mode] for flag in FEATURES})
    source = None
    if comm.rank == 0:
        folder.mkdir()
        if args.resume_from:
            parents = list(mpi_resume.parent_markers(options))
            key = cavity_cache_key(options, *parents)
            source = Path(str(args.resume_from)+'.cavity-pieces')/key
            if not (source/'seam-retry.npz').is_file():
                raise ValueError(f'{mode}: no compatible saved seam retry at {source}')
            destination = Path(str(prefix)+'.cavity-pieces')/key
            if source.resolve() in destination.resolve().parents:
                raise ValueError('Use a work directory outside the source retry cache')
            shutil.copytree(source, destination)
    comm.Barrier()
    team = CavityTeam(comm, options)
    stop, peak = threading.Event(), [0]
    sampler = threading.Thread(target=sample_pss, args=(stop, peak), daemon=True)
    sampler.start()
    start = time.perf_counter()
    failure = None
    try:
        if comm.rank == 0:
            try:
                merge_tiles(dict(options, _cavity_team=team))
            except Exception:
                # Keep diagnostics and let independent modes run after a geometric failure.
                failure = traceback.format_exc()
            finally:
                team.stop()
        else:
            team.serve()
    finally:
        elapsed = time.perf_counter()-start
        stop.set()
        sampler.join()
    wall = comm.reduce(elapsed, op=MPI.MAX, root=0)
    children_visible = Path('/proc/self/task/{}/children'.format(os.getpid())).is_file()
    scope = comm.gather(children_visible, root=0)
    peaks = comm.gather(peak[0], root=0)
    child_rss = comm.reduce(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, op=MPI.MAX, root=0)
    if comm.rank == 0:
        check = report = None
        if failure is None:
            try:
                report = json.loads(prefix.with_suffix('.json').read_text())['remesh_report']
                check = quality(prefix.with_suffix('.npz'), options, args.synthetic)
            except Exception:
                failure = traceback.format_exc()
        summary = dict(mode=mode, ranks=comm.size, wall_seconds=wall, source_retry=str(source) if source else None,
                       max_rank_peak_pss_bytes=max(peaks) or None, sum_of_rank_peak_pss_bytes=sum(peaks) or None,
                       pss_includes_child_processes=all(scope), max_child_rss_kib_since_launch=child_rss,
                       memory_sample_interval_s=1, dem_tolerance_m=task['max_tolerance'], quality=check,
                       parents=[task['tile_a']['npz'], task['tile_b']['npz']], constraints=task['constraints'],
                       remesh_report=report, error=failure)
        mpi_resume.write_marker(directory/(mode+'.json'), summary)
        status = failure.splitlines()[-1] if failure else f"{check['triangles']} output faces"
        print(f"{directory.name}/{mode}: {wall:.3f}s, {status}", flush=True)
        if not failure and not args.keep_mesh:
            shutil.rmtree(folder)
    return comm.bcast(failure is None, root=0)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument('--synthetic', action='store_true')
    src.add_argument('--long-seam', type=int, metavar='ROWS', help='Synthetic retained band, 100 m per row')
    src.add_argument('--plan', type=Path, help='Original Mesher *_mpi_checkpoint.json')
    p.add_argument('--left', type=Path, help='First parent NPZ in production merge order')
    p.add_argument('--right', type=Path, help='Second parent NPZ')
    p.add_argument('--resume-from', type=Path, help='Copy compatible key from PREFIX.cavity-pieces; omit for cold merge')
    p.add_argument('--backend', required=True, help='The original native binary for archived retries')
    p.add_argument('--work-dir', required=True, type=Path)
    p.add_argument('--modes', choices=MODES, nargs='+')
    p.add_argument('--target-faces', type=int, default=50000, help='Use production piece size when replaying')
    p.add_argument('--attempts', type=int, default=12, help='Use original value for a saved retry')
    p.add_argument('--max-active-faces', type=int, default=2000000)
    p.add_argument('--max-vertices', type=int, default=500000)
    p.add_argument('--keep-mesh', action='store_true', help='Keep each validated archive after its JSON is written')
    args = p.parse_args()
    if args.plan and (not args.left or not args.right):
        p.error('--plan requires --left and --right')
    if not args.plan and (args.left or args.right or args.resume_from):
        p.error('archived inputs and retries require --plan')
    if args.long_seam is not None and args.long_seam < 3:
        p.error('--long-seam requires at least three rows for the stream crossings')
    if args.modes is None:
        args.modes = (['topology', 'parallel'] if args.long_seam else
                      [mode for mode in MODES if mode != 'parallel'])
    if min(args.attempts, args.max_active_faces, args.max_vertices, args.target_faces) < 1:
        p.error('resource limits must be positive')
    args.backend = shutil.which(args.backend)
    if not args.backend:
        p.error('native backend not found')
    args.backend = str(Path(args.backend).resolve())
    work = args.work_dir.resolve()
    comm = MPI.COMM_WORLD
    if comm.rank == 0:
        work.mkdir(parents=True, exist_ok=False)
    success = True
    for tolerance in ((20,30) if args.synthetic else (None,)):
        directory = work/(f'{tolerance}m' if args.synthetic else 'long-seam' if args.long_seam else 'archive')
        task = None
        if comm.rank == 0:
            directory.mkdir()
            if args.long_seam:
                task = long_seam_task(directory/'inputs', args.backend, args.long_seam)
            elif args.synthetic:
                task = synthetic_task(directory/'inputs', args.backend, tolerance)
            else:
                task = archived_task(args)
        task = comm.bcast(task, root=0)
        for mode in args.modes:
            if not run_case(comm, directory, task, mode, args):
                success = False
    return 0 if success else 1


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except Exception:
        traceback.print_exc()
        if MPI.COMM_WORLD.size > 1:
            MPI.COMM_WORLD.Abort(1)
        raise
