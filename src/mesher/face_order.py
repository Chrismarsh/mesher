"""A reusable mapping between Mesher face IDs and the rows owned by CHM ranks."""

from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import tempfile

import numpy as np

from .hilbert import hilbert_order
from .mesh_store import batches, copy_array, disk_array
from .mesher_utls.mpi_progress import StepProgress


# Increment this when changing METIS options, the Hilbert convention or the
# cache format. The current partitioner uses the unweighted graph and defaults.
_ORDERING = 'metis-defaults-hilbert-1'


@dataclass(frozen=True, eq=False)
class FaceOrder:
    sizes: list
    order: np.memmap    # CHM row -> original Mesher face
    inverse: np.memmap  # original Mesher face -> CHM row


def _digest(*arrays):
    """Hash numeric values in bounded slices, including the strided XY view."""
    digest = hashlib.sha256()
    for array in arrays:
        digest.update(str((array.shape, array.dtype.str)).encode())
        for lo, hi in batches(len(array)):
            digest.update(np.ascontiguousarray(array[lo:hi]).data.cast('B'))
    return digest.hexdigest()


def _checksum(plan):
    # Rank boundaries matter even when two partitions happen to yield the
    # same permutation. Cover them together with both directions of the map.
    return _digest(np.asarray(plan.sizes, dtype=np.int64), plan.order, plan.inverse)


def _load(directory, key, nfaces):
    """Treat partial, stale and damaged caches as misses before using any index."""
    try:
        with (directory / 'manifest.json').open() as stream:
            info = json.load(stream)
        if not isinstance(info, dict) or info.get('key') != key:
            return None
        sizes = info['sizes']
        if (not isinstance(sizes, list) or len(sizes) != key['partitions']
                or any(type(n) is not int or n <= 0 for n in sizes) or sum(sizes) != nfaces):
            return None
        maps = []
        for name in ('order.npy', 'inverse.npy'):
            # Parse only NPY. np.load would also try to open a ZIP archive
            # if a damaged file happened to start with the ZIP signature.
            array = np.lib.format.open_memmap(directory / name, mode='r')
            if array.shape != (nfaces,) or array.dtype != np.int32:
                return None
            maps.append(array)
        plan = FaceOrder(sizes, *maps)
        if info['checksum'] == _checksum(plan):
            return plan
    except (OSError, EOFError, ValueError, KeyError, OverflowError, TypeError):
        pass
    return None


def _build(mesh, partitions, work, show_progress):
    """Run METIS once on the whole graph, then change only within-rank order."""
    from .tools.meshpermutation import metis_face_order
    nfaces = len(mesh['elem'])
    with StepProgress(f'Partitioning {nfaces:,} faces for {partitions} CHM ranks with METIS',
                      enabled=show_progress):
        sizes, grouped = metis_face_order(mesh['neigh'], partitions)
        order = copy_array(work / 'order.npy', grouped, np.int32)
        del grouped
    with StepProgress('Ordering faces along a Hilbert curve within each CHM rank', enabled=show_progress):
        hilbert_order(mesh['vertex'], mesh['elem'], order, sizes)
        order.flush()
        inverse = disk_array(work / 'inverse.npy', (nfaces,), np.int32)
        for lo, hi in batches(nfaces):
            inverse[order[lo:hi]] = np.arange(lo, hi, dtype=np.int32)
        inverse.flush()
    return FaceOrder(sizes.tolist(), order, inverse)


def get_face_order(mesh, partitions, cache_root, *, show_progress=False):
    """Reuse a complete order across parameter-only reruns and PBS restarts.

    Called under Mesher's output lock. Heights and parameter values can change
    independently of adjacency and XY centroids. Worker and writer counts only
    split row ranges and never determine CHM ownership.
    """
    nfaces = len(mesh['elem'])
    if not 2 <= partitions <= nfaces:
        raise ValueError(f'hdf5_partition_ranks must be between 2 and the number of faces ({nfaces})')
    if max(nfaces, len(mesh['vertex'])) > np.iinfo(np.int32).max:
        raise ValueError('CHM HDF5 requires face and vertex counts within signed 32-bit range')
    directory = Path(cache_root) / f'face-order-{partitions}'
    directory.mkdir(parents=True, exist_ok=True)
    with StepProgress('Checking cached face order', enabled=show_progress):
        key = dict(method=_ORDERING, partitions=int(partitions),
                   geometry=_digest(mesh['vertex'][:, :2], mesh['elem'], mesh['neigh']))
        plan = _load(directory, key, nfaces)
    if plan is not None:
        if show_progress:
            print(f'Reusing cached face order for {partitions} CHM ranks', flush=True)
        return plan

    # Commit the manifest last. If interrupted between renames, the old
    # checksum cannot authorize a mixture of old and new maps.
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        work = Path(tmp)
        plan = _build(mesh, partitions, work, show_progress)
        with (work / 'manifest.json').open('w') as stream:
            json.dump(dict(key=key, sizes=plan.sizes, checksum=_checksum(plan)), stream)
        sizes = plan.sizes
        del plan
        for name in ('order.npy', 'inverse.npy', 'manifest.json'):
            os.replace(work / name, directory / name)
    # Workers reopen these by name after the staging directory disappears.
    return FaceOrder(sizes, np.lib.format.open_memmap(directory / 'order.npy', mode='r'),
                     np.lib.format.open_memmap(directory / 'inverse.npy', mode='r'))


def ordered_mesh(mesh, plan, directory, *, show_progress=False):
    """Gather connectivity once so all workers and writers read contiguous rows.

    Vertex IDs and opposite-edge slots are unchanged. Only nonnegative
    neighbours are face IDs. Indexing inverse[-1] would create false links
    across every physical boundary.
    """
    elements = disk_array(Path(directory) / 'ordered-elements.npy', mesh['elem'].shape, np.int32)
    neighbours = disk_array(Path(directory) / 'ordered-neighbours.npy', mesh['neigh'].shape, np.int32)
    with StepProgress('Reordering connectivity', len(elements), 'faces', enabled=show_progress) as step:
        for lo, hi in batches(len(elements)):
            source = plan.order[lo:hi]
            elements[lo:hi] = mesh['elem'][source]
            adjacent = mesh['neigh'][source]
            internal = adjacent >= 0
            adjacent[internal] = plan.inverse[adjacent[internal]]
            neighbours[lo:hi] = adjacent
            step.completed = hi
        elements.flush()
        neighbours.flush()
    return dict(mesh, elem=elements, neigh=neighbours)
