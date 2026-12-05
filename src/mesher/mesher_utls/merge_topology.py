"""Optional topology for disk-backed merges, authenticated against its geometry.

The mesh archive remains the source of truth. Keep the derived data in a
separate atomic ZIP so old checkpoints/readers still work and a stale or
interrupted cache can always be rebuilt. A mesh and sidecar may temporarily
belong to different generations during publication; the geometry signature
prevents pairing old face IDs with new coordinates or connectivity.
"""
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import zipfile
import zlib

import numpy as np

from mesher.mesh_store import batches
from mesher.mesh_topology import build_neighbours
from .disk_frontier import face_area_sum


def topology_path(mesh):
    """The cache follows its archive even when a tile has no run manifest."""
    return Path(mesh).with_suffix('.topology.zip')


def geometry_key(mesh):
    """Use the same ZIP member sizes and CRCs that authenticate resume markers.

    open_mesh_arrays checks the geometry payload CRCs during extraction. For
    inputs it and this function share a file descriptor, so a replacement of
    the input pathname cannot change the identity of the arrays mid-read.
    """
    with zipfile.ZipFile(mesh) as archive:
        return [[info.file_size, info.CRC]
                for info in (archive.getinfo('verts.npy'), archive.getinfo('tris.npy'))]


def summarize(vertices, triangles, neighbours, work):
    """Record open edge locations and physical area in a bounded pass.

    Even a fragmented tile with millions of boundary edges need not collect
    Python objects for all of them. Neighbour -1 in slot j means the edge
    opposite vertex j, on both the original tile and a previously merged pair.
    """
    areas = []
    with tempfile.NamedTemporaryFile(dir=work, prefix='open-edges-', delete=False) as stream:
        for lo, hi in batches(len(triangles)):
            areas.append(face_area_sum(vertices, triangles[lo:hi]))
            boundary = np.argwhere(neighbours[lo:hi] < 0)
            boundary[:, 0] += lo
            np.ascontiguousarray(boundary, dtype=np.int64).tofile(stream)
        count = stream.tell() // 16
    edges = (np.memmap(stream.name, mode='r', dtype=np.int64, shape=(count, 2))
             if count else np.empty((0, 2), dtype=np.int64))
    return edges, math.fsum(areas)


def _write_rows(archive, name, rows, dtype):
    """Narrow a batch at a time; a full second adjacency table can be gigabytes."""
    with archive.open(name + '.npy', 'w', force_zip64=True) as stream:
        header = dict(shape=rows.shape, fortran_order=False, descr=dtype.str)
        np.lib.format.write_array_header_1_0(stream, header)
        for lo, hi in batches(len(rows)):
            stream.write(np.ascontiguousarray(rows[lo:hi], dtype=dtype).data.cast('B'))


def save(path, key, neighbours, summary):
    """Commit the cache after finishing the complete arrays and ZIP directory."""
    edges, area = summary
    # Face counts above the signed 32-bit range keep their full-width IDs.
    dtype = np.dtype('int32' if len(neighbours) <= np.iinfo(np.int32).max else 'int64')
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix='.topology-', delete=False) as stream:
        temporary = Path(stream.name)
        try:
            with zipfile.ZipFile(stream, 'w', compression=zipfile.ZIP_STORED, allowZip64=True) as archive:
                archive.writestr('source.json', json.dumps(dict(version=1, geometry=key, area=area)))
                _write_rows(archive, 'neighbours', neighbours, dtype)
                _write_rows(archive, 'boundary', edges, dtype)
            stream.close()
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)


def _read(path, key, nfaces, work):
    """Verify CRCs while streaming into private, read-only memory mappings."""
    try:
        with zipfile.ZipFile(path) as archive:
            info = json.loads(archive.read('source.json'))
            if info['version'] != 1 or info['geometry'] != key:
                return None
            area = float(info['area'])
            if not math.isfinite(area) or area < 0:
                return None
            arrays = []
            for name, columns in [('neighbours', 3), ('boundary', 2)]:
                target = work / (name + '.npy')
                with archive.open(name + '.npy') as source, target.open('wb') as out:
                    shutil.copyfileobj(source, out, length=1024 * 1024)
                a = np.load(target, mmap_mode='r', allow_pickle=False)
                if (a.ndim != 2 or a.shape[1] != columns or a.dtype.kind != 'i'
                        or a.dtype.itemsize not in (4, 8) or not a.flags.c_contiguous):
                    return None
                arrays.append(a)
            neighbours, edges = arrays
            if len(neighbours) != nfaces or len(edges) > 3 * nfaces:
                return None
            # Boundary rows are sparse and immediately index both tables.
            # Reject impossible owners or a claimed exterior with a neighbour
            # before any consumer uses those IDs to assemble the disk polygon.
            for lo, hi in batches(len(edges)):
                faces, slots = edges[lo:hi].T
                if (np.any(faces < 0) or np.any(faces >= nfaces)
                        or np.any(slots < 0) or np.any(slots >= 3)
                        or np.any(neighbours[faces, slots] != -1)):
                    return None
            return neighbours, (edges, area)
    except (OSError, EOFError, ValueError, TypeError, KeyError, zipfile.BadZipFile, zlib.error):
        # Losing a cache must never mean losing its otherwise valid parent mesh.
        return None


def input_topology(mesh, mesh_path, vertices, triangles, work, enabled, retry_cache=None):
    """Get validated topology for the input, rebuilding legacy archives once.

    Legacy parents can be read-only. Keep their newly computed tables under
    this pair's retry directory so a timeout does not force another edge sort.
    """
    work.mkdir()
    if enabled:
        key = geometry_key(mesh)
        for path in (topology_path(mesh_path), retry_cache):
            if path is not None:
                result = _read(path, key, len(triangles), work)
                if result is not None:
                    return result[0], result[1], True
    neighbours = (build_neighbours(triangles, len(vertices), vertices, chunk_size=32768,
                                   output_path=work/'adjacency.npy', temporary_directory=work)
                  if len(triangles) else np.empty((0, 3), dtype=np.int64))
    summary = summarize(vertices, triangles, neighbours, work) if enabled else None
    if enabled and retry_cache is not None:
        save(retry_cache, key, neighbours, summary)
    return neighbours, summary, False
