"""Time the coverage check on one large disk parent as a small part of its seam advances.

From the checkout, run PYTHONPATH=src python tests/benchmark_disk_frontier.py.
Both implementations see identical memory-mapped geometry and masks. These are
warm-cache, single-process coverage timings, independent of MPI and native refinement.
"""
import argparse
import json
from pathlib import Path
import resource
import tempfile
import time

import numpy as np

from mesher.mesher_utls.disk_frontier import DiskFrontier
from mesher.mesher_utls.disk_merge import inactive_coverage
from mesher.mesher_utls.merge_topology import summarize


def grid(directory, nx, ny):
    """Construct exact face/slot adjacency without timing a whole-mesh edge sort."""
    def mapped(name, rows, columns, dtype):
        return np.lib.format.open_memmap(directory / (name + '.npy'), mode='w+',
                                         dtype=dtype, shape=(rows, columns))

    stride = nx + 1
    vertices = mapped('v', stride * (ny + 1), 3, np.float64)
    faces = mapped('t', 2 * nx * ny, 3, np.int64)
    neighbours = mapped('n', len(faces), 3, np.int64)
    x = np.arange(stride)
    for y in range(ny + 1):
        start = y * stride
        row = vertices[start:start + stride]
        row[:, 0] = x + 2e6
        row[:, 1] = y + 3e6
        row[:, 2] = 0
        if y == ny:
            break
        # Split each square on its southwest-to-northeast diagonal.
        sw = start + x[:-1]
        ne = sw + stride + 1
        i = 2 * (y * nx + x[:-1])
        faces[i] = np.column_stack((sw, sw + 1, ne))
        faces[i + 1] = np.column_stack((sw, ne, sw + stride))
        neighbours[i] = np.column_stack((i + 3, i + 1, i - 2 * nx + 1))
        neighbours[i + 1] = np.column_stack((i + 2 * nx, i - 2, i))
        neighbours[i[-1], 0] = neighbours[i[0] + 1, 1] = -1
        if y == 0:
            neighbours[i, 2] = -1
        if y == ny - 1:
            neighbours[i + 1, 0] = -1
    for array in (vertices, faces, neighbours):
        array.flush()
    return vertices, faces, neighbours


def benchmark(directory, nx, ny, retries):
    mesh = grid(directory, nx, ny)
    active = np.zeros((ny, nx, 2), dtype=bool)
    active[:, :4, :] = True
    mask = active.ravel()
    started = time.perf_counter()
    summary = summarize(*mesh, directory)
    summary_seconds = time.perf_counter() - started
    started = time.perf_counter()
    frontier = DiskFrontier(*mesh, mask, summary)
    init_seconds = time.perf_counter() - started

    # Expand a connected band along a fifth of the seam. Each retry loads only
    # these new faces, while both algorithms must still polygonize the full perimeter.
    y = np.arange(ny // 3, ny // 3 + ny // 5)
    timings = []
    for step in range(retries + 1):
        added = np.empty(0, dtype=int)
        if step:
            cells = y * nx + 3 + step
            added = (2 * cells[:, None] + [0, 1]).ravel()
        mask[added] = True
        results, times = {}, {}
        modes = ('reference', 'incremental')
        for mode in (modes if step % 2 == 0 else reversed(modes)):
            started = time.perf_counter()
            if mode == 'incremental':
                frontier.activate(added)
                results[mode] = inactive_coverage(*mesh, mask, frontier)
            else:
                results[mode] = inactive_coverage(*mesh, mask)
            times[mode] = time.perf_counter() - started
        reference, current = results['reference'], results['incremental']
        if reference[1:] != current[1:] or not reference[0].equals(current[0]):
            raise AssertionError(f'Step {step}: different footprint, cut owners or endpoint IDs')
        if frontier.area != reference[0].area:
            raise AssertionError(f'Step {step}: different disk area')
        timings.append(dict(times, added=len(added), cut_edges=len(reference[1])))
    return dict(faces=len(mesh[1]), grid_cells=[nx, ny], retries=retries,
                summary_seconds=summary_seconds, frontier_init_seconds=init_seconds,
                initial_coverage=timings[0], retry_coverage=timings[1:],
                reference_retry_seconds=sum(t['reference'] for t in timings[1:]),
                incremental_retry_seconds=sum(t['incremental'] for t in timings[1:]),
                activated_after_initial=frontier.faces_added, area_rescans=frontier.area_rescans,
                final_boundary_slots=len(frontier.slots), mapped_mesh_bytes=sum(a.nbytes for a in mesh),
                process_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cols', type=int, default=1000)
    parser.add_argument('--rows', type=int, default=640)
    parser.add_argument('--retries', type=int, default=8)
    args = parser.parse_args()
    if args.rows < 5 or args.retries < 1 or args.cols <= 4 + args.retries:
        parser.error('Grid requires rows >= 5, retries >= 1 and cols > 4 + retries.')
    with tempfile.TemporaryDirectory() as work:
        print(json.dumps(benchmark(Path(work), args.cols, args.rows, args.retries), indent=2))
