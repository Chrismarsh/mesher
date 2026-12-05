"""Share seam refinement across a tile pair's existing MPI ranks.

Each artificial cut has one ordered subdivision shared by both incident pieces.
A worker may discover extra vertices there. Retry just the side missing a point,
then remove a troublesome cut locally if the two triangulations keep disagreeing.
Only validated pieces reach the restart cache. The pair's ordinary disk-interface
check still decides whether the assembled candidate can be published. When
faces are retained, only independent components are distributed. Their real
interfaces keep the owner identities needed for local two-sided repair.
"""
from collections import defaultdict
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
import zipfile
import zlib

import numpy as np
from shapely import STRtree
from shapely.geometry import LineString, MultiPolygon, box
from shapely.errors import GEOSException

from mesher.mesh_topology import build_neighbours, MeshTopologyError
from . import mpi_remesh as remesh
from .mpi_progress import report_phase


@dataclass
class Piece:
    # Reclip the original polygon when removing a cut. Unioning clipped halves
    # would leave an artificial vertex on a formerly straight physical boundary.
    source: object
    lo: float
    hi: float
    domain: object
    result: object = None


@dataclass
class PieceJob:
    domain: object
    streams: list
    pins: list
    cache: Path
    # None identifies an artificial slab. A retained component can have zero
    # interfaces (an island). Entries map local interface order to parent IDs.
    retained: list = None
    epsilon: float = None


def _slab(source, axis, lo, hi):
    bounds = list(source.bounds)
    if lo == bounds[axis] and hi == bounds[axis+2]:
        return Piece(source, lo, hi, source)
    bounds[axis], bounds[axis+2] = lo, hi
    clipped = source.intersection(box(*bounds))
    if clipped.area > 0:
        return Piece(source, lo, hi, remesh.polygon_domain(clipped))
    return None


def _pieces(domain, axis, count):
    # Approximate work using area within the active region. Keep holes with
    # their polygon and batch tiny islands so each CGAL start has useful work.
    target = domain.area / count
    small, area, pieces = [], 0., []

    def flush():
        if small:
            source = small[0] if len(small) == 1 else MultiPolygon(small)
            pieces.append(_slab(source, axis, source.bounds[axis], source.bounds[axis+2]))
            small.clear()

    for polygon in getattr(domain, 'geoms', [domain]):
        n = math.ceil(polygon.area / target)
        if n == 1:
            if area + polygon.area > target:
                flush()
                area = 0.
            small.append(polygon)
            area += polygon.area
            continue
        lo, hi = polygon.bounds[axis], polygon.bounds[axis+2]
        cuts = np.linspace(lo, hi, n+1)
        for a, b in zip(cuts, cuts[1:]):
            piece = _slab(polygon, axis, a, b)
            if piece is not None:
                pieces.append(piece)
    flush()
    return pieces


def _cuts(pieces):
    # Physical boundaries can run along the same coordinate as a cut (holes,
    # inlets). Only positive-length boundary shared by the two slabs belongs
    # to this negotiation. Point contacts share a vertex during exact assembly.
    cuts = {}
    for i, (left, right) in enumerate(zip(pieces, pieces[1:])):
        if left.source is right.source and left.hi == right.lo:
            shared = left.domain.boundary.intersection(right.domain.boundary)
            for line in remesh.line_parts(shared):
                xy = list(line.coords)
                for a, b in zip(xy, xy[1:]):
                    if a != b:
                        cuts[tuple(sorted((a, b)))] = (i, i+1)
    return cuts


def _solve_piece(job, options):
    """Publish a complete, independently validated native result in one rename."""
    domain, streams, pins, cache = job.domain, job.streams, job.pins, job.cache
    # checkpoint_run and parent generations scope the directory. The key also
    # changes when the exact footprint, clipped streams or requested pins change.
    digest = hashlib.sha256(domain.normalize().wkb)
    for line in streams:
        digest.update(line.wkb)
    digest.update(repr(pins).encode())
    if job.retained is not None:
        # Parent IDs may be renumbered after another component grows. Hash the
        # oriented edges in local order and translate their IDs on every read.
        digest.update(b'retained-v1' + job.epsilon.hex().encode())
        for _, line in job.retained:
            digest.update(line.wkb)
    path = cache / (digest.hexdigest() + '.npz')
    if path.exists():
        try:
            with np.load(path, allow_pickle=False) as data:
                # Reading the payload checks its ZIP CRC before trusting a
                # previous allocation's result. No incomplete writer is visible.
                for key in ('vertices', 'triangles', 'boundary', 'constrained'):
                    data[key]  # np.load is lazy, access each array to check its CRC.
                chains = json.loads(data['chains'].item())
                if job.retained is not None:
                    json.loads(data['interfaces'].item())
            return path, chains, {}, True
        except (OSError, ValueError, EOFError, KeyError, zipfile.BadZipFile, zlib.error):
            pass

    segments = [LineString([a, b]) for chain in pins for a, b in zip(chain, chain[1:])]
    directory = Path(options['out_prefix']).parent if 'out_prefix' in options else cache.parent
    fixed = segments if job.retained is None else [line for _, line in job.retained]
    patch = remesh.remesh_domain(domain, streams, options, directory, fixed,
                                 retained_edges=((i, line.coords) for i, line in enumerate(fixed))
                                 if job.retained is not None else None, return_constrained_edges=True,
                                 return_neighbours=True, component_epsilon=job.epsilon)
    vertices, triangles = patch
    # Confirm that every reported child is an actual boundary edge. Merely
    # having the same vertex set would allow a hanging node or an interior edge.
    adjacency = patch.neighbours
    faces, slots = np.nonzero(adjacency < 0)
    boundary = set(zip(triangles[faces, (slots+1)%3], triangles[faces, (slots+2)%3]))
    lineage = {item['id']: item['vertices'] for item in patch.interfaces}
    if set(lineage) != set(range(len(fixed))) or len(patch.interfaces) != len(fixed):
        raise remesh.PatchError('Missing cavity interface lineage')
    # A retained edge can be oblique and oriented either way. Verify the
    # native children by vertex ID before caching. Its end coordinates must
    # survive exactly; a rounded coordinate is not a neighbour relationship.
    if job.retained is not None:
        for i, line in enumerate(fixed):
            ids = lineage[i]
            if (len(ids) < 2 or min(ids) < 0 or max(ids) >= len(vertices)
                    or tuple(vertices[ids[0], :2]) != line.coords[0]
                    or tuple(vertices[ids[-1], :2]) != line.coords[-1]
                    or any((a, b) not in boundary and (b, a) not in boundary for a, b in zip(ids, ids[1:]))):
                raise remesh.PatchError('Invalid retained component interface')
    chains = []
    index = 0
    for chain in pins:
        agreed = [chain[0]]
        for a, b in zip(chain, chain[1:]):
            ids = lineage[index]
            index += 1
            if len(ids) < 2 or min(ids) < 0 or max(ids) >= len(vertices):
                raise remesh.PatchError('Invalid cavity cut vertex IDs')
            xy = list(map(tuple, vertices[ids, :2].tolist()))
            axis = 0 if a[0] == b[0] else 1
            if (xy[0] != a or xy[-1] != b or xy != sorted(set(xy)) or any(p[axis] != a[axis] for p in xy)
                    or any((j, k) not in boundary and (k, j) not in boundary for j, k in zip(ids, ids[1:]))):
                raise remesh.PatchError('Invalid cavity cut subdivision')
            agreed.extend(xy[1:])
        chains.append(agreed)
    with tempfile.NamedTemporaryFile(dir=cache, suffix='.npz', delete=False) as stream:
        tmp = Path(stream.name)
        try:
            border = np.unique(triangles[faces[:, None], (slots[:, None] + [1, 2]) % 3])
            constrained = np.asarray(patch.constrained_edges or [], dtype=np.int64).reshape(-1, 2)
            np.savez(stream, vertices=vertices, triangles=triangles, chains=json.dumps(chains),
                     boundary=border, constrained=constrained,
                     interfaces=json.dumps(patch.interfaces if job.retained is not None else []))
            stream.close()
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)
    return path, chains, patch.stats, False


def _component_error(job, exc):
    """Marshal the native error evidence without leaking component-local IDs."""
    if job.retained is not None:
        if isinstance(exc, remesh.PatchPrecisionError):
            if any(i < 0 or i >= len(job.retained) for i in exc.interface_ids):
                return 'error', 'Native solver returned an unknown retained interface ID'
            return 'precision', ([job.retained[i][0] for i in exc.interface_ids], exc.epsilon, str(exc))
        if isinstance(exc, remesh.PatchBoundaryRoundoff):
            # Re-find the owners on the coordinator, which also knows about
            # faces outside the local component and the immutable disk cut.
            return 'roundoff', (str(exc), exc.chords, exc.preflight_only)
        if isinstance(exc, remesh.PatchQualityError):
            # Native angle witnesses use IDs from this worker's fixed-edge
            # file. An explicitly empty list denotes a sector between two
            # physical rays. Older, geometric witnesses omit the field.
            failures = []
            for face in exc.failures:
                if 'input_interface_ids' in face:
                    local = face['input_interface_ids']
                    if any(i < 0 or i >= len(job.retained) for i in local):
                        return 'error', 'Native solver returned an unknown quality interface ID'
                    face = dict(face, input_interface_ids=[job.retained[i][0] for i in local])
                failures.append(face)
            return 'quality', (str(exc), failures)
        if isinstance(exc, remesh.PatchEdgeError):
            return 'edge', (str(exc), exc.edge)
    return 'geometry', str(exc)


class CavityTeam:
    """A flat MPI team for one tile pair. Rank zero also runs patch jobs."""
    def __init__(self, comm, options):
        self.comm = comm
        self.options = options

    def _work(self, jobs):
        results = []
        for job in jobs:
            try:
                result = _solve_piece(job, self.options)
                results.append(('ok', result))
            except remesh.BackendTerminated as exc:
                results.append(('fatal', str(exc)))
            except (MeshTopologyError, GEOSException) as exc:
                results.append(_component_error(job, exc))
            except Exception as exc:
                # All ranks must reach gather even on I/O or backend failures.
                results.append(('error', f'{type(exc).__name__}: {exc}'))
        return results

    def serve(self):
        while True:
            jobs = self.comm.scatter(None, root=0)
            if jobs is None:
                return
            self.comm.gather(self._work(jobs), root=0)

    def stop(self):
        self.comm.scatter([None] * self.comm.size, root=0)

    def map(self, jobs):
        # Costlier regions start first. The on-disk outputs keep triangle
        # buffers off the MPI wire and out of the coordinator's result queue.
        order = sorted(range(len(jobs)), key=lambda i: jobs[i].domain.area, reverse=True)
        buckets = [order[i::self.comm.size] for i in range(self.comm.size)]
        local = self.comm.scatter([[jobs[i] for i in bucket] for bucket in buckets], root=0)
        gathered = self.comm.gather(self._work(local), root=0)
        results = [None] * len(jobs)
        for bucket, batch in zip(buckets, gathered):
            for i, result in zip(bucket, batch):
                results[i] = result
        # All ranks reached gather. Process fatal failures before geometric
        # ones, and use job order for reproducible ownership on any team size.
        for status, value in results:
            if status == 'fatal':
                raise remesh.BackendTerminated(value)
            if status == 'error':
                raise RuntimeError(value)
        for status, value in results:
            if status == 'precision':
                ids, epsilon, message = value
                error = remesh.PatchPrecisionError(ids, epsilon)
                error.args = (message,)
                raise error
            if status == 'roundoff':
                message, chords, preflight = value
                raise remesh.PatchBoundaryRoundoff(message, chords, preflight_only=preflight)
            if status == 'quality':
                raise remesh.PatchQualityError(*value)
            if status == 'edge':
                raise remesh.PatchEdgeError(*value)
        return [value if status == 'ok' else None for status, value in results]


def _assemble(paths, domain, constraints, options, retained_ids=None):
    # Read each archive once into the combined working arrays. Deduplicate by
    # exact XY in one pass rather than repeatedly copying a growing mesh.
    vertices, triangles, constrained = [], [], []
    shared_ids = {}
    interfaces = []
    offset = 0
    for i, path in enumerate(paths):
        with np.load(path) as data:
            v, t = data['vertices'], data['triangles']
            edge_ids, border = data['constrained'], data['boundary']
            lineage = json.loads(data['interfaces'].item()) if retained_ids is not None else []
        # Only boundary vertices can belong to two nonoverlapping pieces.
        # Keep this map proportional to perimeter and enforce the vertex budget
        # before accumulating another piece in the coordinator.
        ids = np.full(len(v), -1, dtype=np.int64)
        for j in border:
            ids[j] = shared_ids.get(tuple(v[j, :2]), -1)
        new = ids < 0
        count = int(new.sum())
        if offset + count > options.get('remesh_max_vertices', 500000):
            raise remesh.PatchError('Patch vertex budget exceeded across cavity pieces')
        ids[new] = offset + np.arange(count)
        for j in border[new[border]]:
            shared_ids[tuple(v[j, :2])] = ids[j]
        vertices.append(v[new])
        triangles.append(ids[t])
        constrained.append(ids[edge_ids])
        for edge in lineage:
            interfaces.append({'id': retained_ids[i][edge['id']], 'vertices': ids[edge['vertices']].tolist()})
        offset += count
    v, t = np.concatenate(vertices), np.concatenate(triangles)
    neighbours = build_neighbours(t, len(v), v)
    coverage = remesh.mesh_coverage(v, t, neighbours)
    if coverage.symmetric_difference(domain).area > remesh.area_tolerance(domain):
        raise remesh.PatchError('Parallel cavity assembly changed the domain')
    if constraints:
        remesh._validate_stream_edges(v, t, neighbours, domain, constraints, np.concatenate(constrained))
    return remesh.PatchResult(v, t, sorted(interfaces, key=lambda edge: edge['id']), {})


def _retained_groups(domain, fixed, owners, retained):
    """Separate defects only when their geometry and editable neighbourhoods are disjoint.

    A polygon boundary is a hard limit on a worker's proposed patch. Its
    native refinement may still split a retained edge. Distinct polygons
    whose owning triangles share a vertex could then need to change the same
    neighbourhood; give them one solve. Recompute groups after every release.
    """
    if domain.geom_type != 'MultiPolygon' or len(domain.geoms) < 2:
        return []
    parts = list(domain.geoms)
    tree = STRtree(parts)
    parent = list(range(len(parts)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    epsilon = remesh._coordinate_tolerance(domain)
    for i, polygon in enumerate(parts):
        # Wider-domain precision is intentional. Near-touching components
        # must see one another in native clearance checks and point contacts
        # must never receive two independently rounded representations.
        left, bottom, right, top = polygon.bounds
        window = box(left-epsilon, bottom-epsilon, right+epsilon, top+epsilon)
        for j in tree.query(window):
            if j < i and polygon.distance(parts[j]) <= epsilon:
                parent[root(i)] = root(j)

    # Positive-length fixed edges must have exactly one incident component.
    # Never clip or snap them to manufacture a match. The ordinary solve
    # can identify owners of an ambiguous edge and grow their cavity.
    assigned = [[] for _ in parts]
    owner_vertices = {}
    if fixed:
        edge_ids, polygons = tree.query(fixed, predicate='covered_by')
        if len(edge_ids) != len(fixed) or len(np.unique(edge_ids)) != len(fixed):
            return []
        for edge_id, i in zip(edge_ids, polygons):
            assigned[i].append((int(edge_id), fixed[edge_id]))
            for vertex in retained[owners[edge_id]]:
                j = owner_vertices.setdefault(vertex, i)
                if i != j:
                    parent[root(i)] = root(j)

    groups = defaultdict(list)
    for i in range(len(parts)):
        groups[root(i)].append(i)
    if len(groups) < 2:
        return []
    return [(parts[ids[0]] if len(ids) == 1 else MultiPolygon([parts[i] for i in ids]),
             [edge for i in ids for edge in assigned[i]]) for ids in groups.values()]


def _add_native_stats(stats, timings):
    # Native times are worker CPU/wall sums, so they can exceed elapsed MPI
    # wall time. Preserve their original meaning across both scheduling modes.
    for key, value in timings.items():
        if key.endswith('_seconds') or key in ('refinement_steps', 'quality_repair_vertices', 'raster_evaluations'):
            stats[key] += value


def solve_retained(domain, constraints, options, fixed, owners, retained, phase):
    """Use the current pair's ranks without cutting through any retained edge."""
    try:
        groups = _retained_groups(domain, fixed, owners, retained)
    except GEOSException as exc:
        remesh.debug_log(options, f'Cannot safely partition retained components: {exc}')
        return None
    if not groups:
        return None
    team, cache = options['_cavity_team'], options['_cavity_cache']
    cache.mkdir(parents=True, exist_ok=True)
    tree = STRtree(constraints)
    epsilon = remesh._coordinate_tolerance(domain)
    jobs = []
    for geometry, edges in groups:
        # The native mesher clips lines itself. Pass original coordinates, so
        # an intersection with a stream is constructed only once per group.
        streams = [constraints[i] for i in sorted(tree.query(geometry, predicate='intersects'))]
        jobs.append(PieceJob(geometry, streams, [], cache, edges, epsilon))
    report_phase(options, f'{phase} | solving {len(groups)} independent retained repair groups '
                         f'on {min(team.comm.size, len(groups))} ranks')
    results = team.map(jobs)
    if any(result is None for result in results):
        # A failure without owner evidence needs the original solve with its
        # complete disk/retained boundary. Completed groups stay checkpointed.
        return None
    try:
        result = _assemble([r[0] for r in results], domain, constraints, options,
                           [[i for i, _ in edges] for _, edges in groups])
    except (MeshTopologyError, GEOSException) as exc:
        if 'Patch vertex budget exceeded' in str(exc):
            raise
        remesh.debug_log(options, f'Retained component assembly rejected: {exc}')
        return None
    stats = defaultdict(float)
    for _, _, timings, _ in results:
        _add_native_stats(stats, timings)
    hits = sum(r[3] for r in results)
    result.stats.update(stats, parallel_retained_groups=len(groups), retained_group_solves=len(groups)-hits,
                        retained_group_cache_hits=hits, retained_parallel_ranks=min(team.comm.size, len(groups)))
    return result


def solve(domain, constraints, options, axis, face_count, phase):
    """Mesh one released cavity using its face count as a cost estimate.

    The axis runs along the original tile interface. Each key in cuts is an
    oriented segment, always ordered by increasing coordinate, and its values
    identify the two incident pieces. Pins contain the ordered vertices each
    future solve must reproduce on that segment. A result stays eligible as
    long as it already supplies all the pins requested by its neighbours.
    """
    count = math.ceil(face_count / options['cavity_target_faces'])
    try:
        pieces = _pieces(domain, axis, count)
    except (MeshTopologyError, GEOSException) as exc:
        remesh.debug_log(options, f'Cannot partition cavity: {exc}')
        return None
    team = options['_cavity_team']
    cache = options['_cavity_cache']
    cache.mkdir(parents=True, exist_ok=True)
    tree = STRtree(constraints)
    cuts = _cuts(pieces)
    pins = {edge: edge for edge in cuts}
    rounds = defaultdict(int)
    stats = defaultdict(float)
    hits = 0
    solves = 0
    while len(pieces) > 1:
        edges = [[] for _ in pieces]
        for edge, owners in cuts.items():
            for i in owners:
                edges[i].append(edge)
        jobs, indices = [], []
        for i, piece in enumerate(pieces):
            if piece.result is not None:
                continue
            streams = [part for k in sorted(tree.query(piece.domain))
                       for part in remesh.line_parts(constraints[k].intersection(piece.domain))]
            jobs.append(PieceJob(piece.domain, streams, [pins[e] for e in edges[i]], cache))
            indices.append(i)
        report_phase(options, f'{phase} | solving {len(jobs)} of {len(pieces)} cavity pieces '
                             f'on {team.comm.size} ranks')
        results = team.map(jobs)
        remove = set()
        observed = {}
        for i, result in zip(indices, results):
            if result is None:
                # A cut can introduce an infeasible acute angle. Restore the
                # original local polygon before assigning blame to a stream.
                for j in (i-1, i):
                    if 0 <= j < len(pieces)-1 and pieces[j].source is pieces[j+1].source:
                        remove.add(j)
                if not remove.intersection({i-1, i}):
                    return None
            else:
                path, chains, timings, cached = result
                hits += int(cached)
                solves += int(not cached)
                _add_native_stats(stats, timings)
                pieces[i].result = path, {e: tuple(map(tuple, ch)) for e, ch in zip(edges[i], chains)}
        if not remove:
            for edge, (i, j) in cuts.items():
                a, b = pieces[i].result[1][edge], pieces[j].result[1][edge]
                if a == b:
                    continue
                rounds[edge] += 1
                # Allow two rounds of incorporating new pins after the first
                # disagreement. A persistent split cascade is cheaper to solve
                # by removing this artificial cut and keeping the native quality checks.
                if rounds[edge] >= 3:
                    remove.add(i)
                else:
                    wanted = tuple(sorted(set(a) | set(b)))
                    pins[edge] = wanted
                    observed[i] = observed.get(i, False) or a != wanted
                    observed[j] = observed.get(j, False) or b != wanted
            if not remove:
                if not observed:
                    try:
                        result = _assemble([piece.result[0] for piece in pieces], domain, constraints, options)
                    except (MeshTopologyError, GEOSException) as exc:
                        if 'Patch vertex budget exceeded' in str(exc):
                            raise
                        remesh.debug_log(options, f'Parallel cavity join rejected: {exc}')
                        return None
                    result.stats.update(stats, parallel_pieces=len(pieces), cavity_ranks=team.comm.size, cached_piece_reads=hits,
                                        piece_solves=solves)
                    return result
                for i, retry in observed.items():
                    if retry:
                        pieces[i].result = None
                continue
        remesh.debug_log(options, f'Removing {len(remove)} artificial cavity cuts after local refinement')
        # Only neighbours of a failed interface lose their accepted piece.
        # Recompute incidence after removing cuts but keep all other archives.
        next_pieces = []
        i = 0
        while i < len(pieces):
            j = i
            while j in remove:
                j += 1
            next_pieces.append(pieces[i] if i == j else
                               _slab(pieces[i].source, axis, pieces[i].lo, pieces[j].hi))
            i = j + 1
        pieces = next_pieces
        cuts = _cuts(pieces)
        pins = {e: pins.get(e, e) for e in cuts}
        for i, piece in enumerate(pieces):
            if piece.result is not None and set(piece.result[1]) != {e for e, owners in cuts.items() if i in owners}:
                piece.result = None
    return None
