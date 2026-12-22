"""Incremental perimeter of immutable disk faces as a merge grows its active seam."""

import math

import numpy as np

from mesher.mesh_store import batches


def _directed_edges(vertices, triangles, neighbours, faces, slots):
    """Orient exposed edges with the retained triangle on the left.

    Slot i faces the edge between vertices i+1 and i+2. Reverse both IDs
    for clockwise triangles before looking up coordinates. This keeps the
    disk vertex map aligned with the geometry used for polygonization.
    """
    rows = triangles[faces]
    points = vertices[rows, :2]
    u, v = points[:, 1]-points[:, 0], points[:, 2]-points[:, 0]
    reverse = u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0] < 0
    ends = rows[np.arange(len(rows))[:, None], (slots[:, None] + [1, 2]) % 3]
    ends[reverse] = ends[reverse, ::-1]
    return faces, ends, vertices[ends, :2], neighbours[faces, slots] >= 0


def boundary_batches(vertices, triangles, neighbours, active=None):
    """Scan either a local retained mesh or the disk faces outside an active seam."""
    for lo, hi in batches(len(triangles)):
        block = neighbours[lo:hi]
        cuts = block < 0
        if active is not None:
            internal = ~cuts
            cuts[internal] = active[block[internal]]
            cuts &= ~active[lo:hi, None]
        faces, slots = np.nonzero(cuts)
        if len(faces):
            yield _directed_edges(vertices, triangles, neighbours, lo+faces, slots)


def _boundary_edges(blocks):
    """Convert only the batches needed for individual owner and vertex lookups."""
    for faces, ends, xy, internal in blocks:
        pairs = zip(map(tuple, xy[:, 0].tolist()), map(tuple, xy[:, 1].tolist()))
        yield from zip(faces.tolist(), map(tuple, ends.tolist()), pairs, internal.tolist())


def selected_boundary(vertices, triangles, neighbours, active):
    """Scan the complete disk mesh when reconstructing the reference perimeter."""
    yield from _boundary_edges(boundary_batches(vertices, triangles, neighbours, active))


def face_area_sum(vertices, rows):
    """Sum the projected triangle areas of one bounded batch in either winding."""
    pts = vertices[rows, :2]
    u, v = pts[:, 1]-pts[:, 0], pts[:, 2]-pts[:, 0]
    return .5*np.abs(u[:, 0]*v[:, 1]-u[:, 1]*v[:, 0]).sum()


def inactive_area(vertices, triangles, active):
    """Sum areas independently of the polygonized boundary for a full audit."""
    return math.fsum(face_area_sum(vertices, triangles[lo:hi][~active[lo:hi]])
                     for lo, hi in batches(len(triangles)))


class DiskFrontier:
    """Track disk boundary owners and disk area under monotone activation of faces.

    Membership keys encode an inactive face ID and its opposite edge slot. A
    disk-to-seam transfer can only remove edges owned by a transferred face
    or expose edges owned by its immediately adjacent disk neighbours. Keeping
    those keys lets retries reconstruct the footprint without traversing all
    faces again, even when the seam has grown holes or split a component.
    """

    def __init__(self, vertices, triangles, neighbours, active, summary):
        self.vertices = vertices
        self.triangles = triangles
        self.neighbours = neighbours
        self.active = active
        physical_slots, total_area = summary
        self.slots = set()
        for lo, hi in batches(len(physical_slots)):
            faces, slots = physical_slots[lo:hi].T
            disk = ~active[faces]
            self.slots.update((3*faces[disk].astype(np.int64) + slots[disk]).tolist())
        self.selected_count = 0
        self.coverage = None
        self.faces_added = 0
        self.area_rescans = 0
        self.area = total_area
        # A saved mask and its parent generation identify the same frontier.
        # Old retry checkpoints therefore need no new section or migration.
        for lo, hi in batches(len(triangles)):
            faces = lo + np.flatnonzero(active[lo:hi])
            self.activate(faces, initial=True)

    def _exposed_slots(self, faces):
        """Identify the disk owners across newly active faces, including junctions."""
        adjacent = self.neighbours[faces].ravel()
        disk = np.unique(adjacent[adjacent >= 0])
        disk = disk[~self.active[disk]]
        adjacent = self.neighbours[disk]
        rows, slots = np.nonzero((adjacent >= 0) & self.active[adjacent])
        return 3*disk[rows].astype(np.int64) + slots

    def activate(self, faces, initial=False):
        """Apply distinct newly active IDs after the caller commits their mask."""
        if not len(faces):
            return
        self.coverage = None
        self.selected_count += len(faces)
        removed_area = []
        for lo, hi in batches(len(faces)):
            rows = np.asarray(faces[lo:hi], dtype=np.int64)
            if not initial:
                for slot in range(3):
                    self.slots.difference_update((3*rows + slot).tolist())
            self.slots.update(self._exposed_slots(rows).tolist())
            removed_area.append(face_area_sum(self.vertices, self.triangles[rows]))
        self.area -= math.fsum(removed_area)
        if self.selected_count == len(self.triangles):
            self.area = 0.
        if not initial:
            self.faces_added += len(faces)

    def boundary_batches(self, trial_faces=None):
        """Read this cut or preview a proposed subdivision before committing it.

        The trial already has its mask set. It must leave the cached keys
        intact: one new unmatched edge causes the entire proposal to roll back.
        """
        slots = self.slots
        if trial_faces is not None and len(trial_faces):
            slots = {key for key in slots if not self.active[key // 3]}
            for lo, hi in batches(len(trial_faces)):
                slots.update(self._exposed_slots(trial_faces[lo:hi]).tolist())
        # Keep deterministic face/slot order while bounding geometry reads
        # independently of the length of the seam.
        keys = sorted(slots)
        for lo, hi in batches(len(keys)):
            faces, slots = np.divmod(np.asarray(keys[lo:hi], dtype=np.int64), 3)
            yield _directed_edges(self.vertices, self.triangles, self.neighbours, faces, slots)

    def boundary(self, trial_faces=None):
        """Yield exact hashable endpoint pairs for the disk join and repair code."""
        yield from _boundary_edges(self.boundary_batches(trial_faces))

    def checked_area(self, polygon_area, tolerance):
        """Re-sum only when cancellation could hide a small remaining component."""
        if abs(float(self.area) - polygon_area) > tolerance:
            # Subtracting nearly the entire source tile can lose the area of a
            # tiny remainder. A direct sum settles whether geometry is valid
            # at the existing tolerance, without relaxing that tolerance.
            self.area = inactive_area(self.vertices, self.triangles, self.active)
            self.area_rescans += 1
        return self.area
