"""Bounded fixed-site reconnection of a seam to an existing disk triangulation."""
import time

from shapely import STRtree
from shapely.geometry import Polygon

from . import mpi_remesh as remesh


def _pair_record(vertices, triangles, face, slot, other, edges, adjacent, streams):
    """Remove the common diagonal, keeping all vertices and the prescribed outer chain."""
    # CDT is free to change connectivity only inside these two triangles. In particular,
    # a stream following the old diagonal cannot be lost to legalization. Leave the
    # whole pair to the normal constrained solver when a physical feature touches it.
    tri = triangles[face]
    a, b = tri[(slot + 1) % 3], tri[(slot + 2) % 3]
    outer = set(triangles[other]) - {a, b}
    if len(outer) != 1 or tri[slot] in outer:
        return None
    corners = [tuple(vertices[i, :2]) for i in (a, tri[slot], b, outer.pop())]
    footprint = Polygon(corners)
    if not footprint.is_valid or footprint.area <= 0:
        return None
    # A nested triangle sharing a base can also produce a simple perimeter,
    # so check the *interiors* are disjoint before trusting this outline.
    first = Polygon(corners[:3])
    second = Polygon([corners[0], corners[2], corners[3]])
    if not first.relate_pattern(second, 'F***1****'):
        return None
    if streams is not None and streams.query(footprint, predicate='intersects').size:
        return None

    ring = []
    for p, q in zip(corners, corners[1:] + corners[:1]):
        if tuple(sorted((p, q))) in edges:
            # The seam owns the existing split coordinates, including points on
            # collinear runs. Do not infer them from line lengths or snap a near miss.
            chain = remesh.split_edge_chain(p, q, adjacent)
            if chain is None:
                return None
            ring.extend(chain[:-1])
        else:
            ring.append(p)
    outline = Polygon(ring)
    if not outline.is_valid or outline.symmetric_difference(footprint).area > remesh.area_tolerance(footprint):
        return None
    if streams is not None and streams.query(outline, predicate='intersects').size:
        return None
    return {'parent': corners, 'boundary': ring}


def reconnect_pairs(inputs, active, missing, adjacent, rejected, accepted, constraints,
                    options, directory, face_capacity, parent_capacity, stats):
    """Try triangles adjacent to a rejected parent, and select disjoint passing pairs.

    This borrows the local candidate search from fixed-site Delaunay merging.
    A split on a disk edge can make the children of its owner too skinny.
    Legalizing the neighbour's diagonal gives those exact sites another
    valid triangulation, sometimes avoiding a much larger cavity solve.
    The existing native backend checks every child with the run's actual
    terrain and shape criteria and verifies the complete outer boundary.
    """
    started = time.perf_counter()
    busy = {(side, f) for side, faces, _ in accepted for f in faces}
    records, owners, seen = [], [], set()
    streams = STRtree(constraints) if constraints else None
    vertex_capacity = options.get('remesh_max_vertices', 500000)
    for side, face in rejected:
        v, t, n = inputs[side]
        for slot, other in enumerate(n[face]):
            if other < 0 or active[side][other] or (side, other) in busy:
                continue
            pair = tuple(sorted((face, int(other))))
            key = (side, pair)
            if key in seen:
                continue
            seen.add(key)
            record = _pair_record(v, t, face, slot, other, missing[side], adjacent, streams)
            if record is None:
                continue
            count = len(record['boundary'])
            if count > vertex_capacity or count - 2 > face_capacity or parent_capacity < 2:
                continue
            record['id'] = len(records)
            records.append(record)
            owners.append(key)
            vertex_capacity -= count

    selected = []
    if records:
        # Several alternative diagonals can resolve the same split. Each
        # proposal is private until all its children pass. Pick in input order
        # so that native response order cannot alter the published triangulation.
        data = remesh.subdivide_parents(records, options, directory)
        for repair in sorted(data['repairs'], key=lambda item: item['id']):
            side, pair = owners[repair['id']]
            children = repair['triangles']
            if (not repair['accepted'] or face_capacity < len(children) or parent_capacity < 2
                    or any((side, f) in busy for f in pair)):
                continue
            selected.append((side, pair, children))
            busy.update((side, f) for f in pair)
            face_capacity -= len(children)
            parent_capacity -= 2

    stats['fixed_vertex_pairs_tested'] = len(records)
    stats['fixed_vertex_seconds'] = time.perf_counter() - started
    return selected
