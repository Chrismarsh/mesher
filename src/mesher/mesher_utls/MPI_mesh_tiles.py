import os
import sys
try:
    from mesher.mesher_utls.bootstrap_utils import check_worker_count, ensure_mesher_on_path
except ModuleNotFoundError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')))
    from mesher.mesher_utls.bootstrap_utils import check_worker_count, ensure_mesher_on_path
ensure_mesher_on_path()
from pathlib import Path
import tempfile
import time
import traceback
import cloudpickle
import numpy as np
from mpi4py import MPI
from mesher.mesher_utls.mpi_resume import publish
from mesher.mesher_utls.mpi_progress import complete_task, debug_log


# Decode the launcher's text flag so a worker disconnects only when it was started by MPI.Spawn.
def str2bool(s: str) -> bool:
    if s.lower() == 'true':
        return True
    return False


# The halo gives seam refinement room outside the owned core. Publish an empty tile too, since
# later merges still need its core bounds.
def mesh_tile(args):
    if args.get("merge_method", "remesh") != "remesh":
        raise ValueError('Shared-edge meshing has been retired; regenerate tasks with mpi_merge_method="remesh"')
    from mesher.mesher_utls.mpi_remesh import load_domain, load_constraints, remesh_domain, tile_domain
    from mesher.mesher_utls import merge_topology
    cache_topology = args.get('remesh_cache_topology', True)
    tile_bbox = args['tile_bbox']
    band = args['band_width']
    domain = tile_domain(load_domain(args['outer_polygon_shp']), tile_bbox, band, args['tile_prefix'],
                         mesher_debug=args.get('mesher_debug', False))
    if domain.is_empty:
        debug_log(args, f'Tile core owns no domain area; skipping halo meshing [{args["tile_prefix"]}]')
        verts, tris = np.empty((0, 3)), np.empty((0, 3), dtype=np.int64)
        neighbours = tris
    else:
        patch = remesh_domain(domain, load_constraints(args['constraints']), args, args['base_dir'],
                              return_neighbours=cache_topology)
        verts, tris = patch
        if cache_topology:
            neighbours = patch.neighbours
    prefix = args['base_dir'] + args['tile_prefix']
    with tempfile.TemporaryDirectory(dir=args['base_dir'], prefix='tile-output-') as work:
        staged = Path(work)/'tile.npz'
        np.savez(staged, verts=verts, tris=tris)
        if cache_topology:
            summary = merge_topology.summarize(verts, tris, neighbours, work)
            merge_topology.save(merge_topology.topology_path(staged), merge_topology.geometry_key(staged),
                                neighbours, summary)
        publish(staged, prefix, dict(tile_bbox=tile_bbox, core_bbox=tile_bbox, band_width=band,
                                     empty_tile=len(tris) == 0, merge_method='remesh'), args)


def _run_tile(args):
    """Only a published archive and its metadata count towards stage progress."""
    mesh_tile(args)
    complete_task(args)


def _schedule_tiles(tasks, world):
    """Give each rank one tile, then hand out the rest as ranks finish.

    Adjacent tiles can all cover expensive terrain. A rank that finishes a
    cheap tile should be able to take the next pending tile immediately.
    Every rank already has the same ordered list from the launcher. Exchange
    only list offsets, since tile IDs can have gaps after a partial resume.
    """
    if world.size == 1 or len(tasks) <= world.size:
        # No spare work to redistribute. Fixed-size launchers may have idle ranks.
        for i in range(world.rank, len(tasks), world.size):
            _run_tile(tasks[i])
        return

    if world.rank:
        i = world.rank
        while i is not None:
            _run_tile(tasks[i])
            world.send(world.rank, dest=0)
            i = world.recv(source=0)
        return

    # Rank zero meshes on a single background thread so even a long native
    # refinement there cannot stall the queue. All MPI calls stay on the main
    # thread. At most one tile per rank is active, including on rank zero.
    from concurrent.futures import ThreadPoolExecutor
    pending = iter(range(world.size, len(tasks)))
    peers = world.size - 1
    with ThreadPoolExecutor(max_workers=1) as pool:
        local = pool.submit(_run_tile, tasks[0])
        while peers:
            if local is not None and local.done():
                local.result()  # Propagate local failures before assigning more work.
                i = next(pending, None)
                local = pool.submit(_run_tile, tasks[i]) if i is not None else None
            if local is not None and not world.iprobe(source=MPI.ANY_SOURCE):
                # A blocking receive could strand rank zero's next tile while
                # the other ranks are busy. Avoid spinning on its CPU core.
                time.sleep(0.01)
                continue
            rank = world.recv(source=MPI.ANY_SOURCE)
            i = next(pending, None)
            world.send(i, dest=rank)
            if i is None:
                peers -= 1
        if local is not None:
            local.result()


def main(pickle_file: str, disconnect: bool, expected_workers=None):
    world = MPI.COMM_WORLD
    if isinstance(disconnect, str):
        disconnect = str2bool(disconnect)

    try:
        check_worker_count(world.size, expected_workers)
        with open(pickle_file, 'rb') as f:
            tasks = cloudpickle.load(f)
        _schedule_tiles(tasks, world)
    except BaseException:
        # A failed worker can leave its peers waiting for a request or reply
        # and a spawned parent waiting in Disconnect. Preserve the traceback
        # and terminate this launch. Published tiles remain usable on resume.
        if world.size > 1 or disconnect:
            traceback.print_exc()
            sys.stderr.flush()
            world.Abort(1)
        raise

    if disconnect:
        comm = MPI.Comm.Get_parent()
        comm.Disconnect()


if __name__ == '__main__':
    main(*sys.argv[1:])
