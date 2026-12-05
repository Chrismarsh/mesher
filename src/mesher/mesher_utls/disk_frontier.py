"""Incremental perimeter of immutable disk faces as a merge grows its active seam."""

import math

import numpy as np

from mesher.mesh_store import batches


def _boundary_edges(vertices, triangles, neighbours, slots):
    """Decode face/slot keys; polygonization needs the inactive face on the left."""
    for key in slots:
        face, slot = divmod(int(key), 3)
        tri = triangles[face]
        p, q, r = vertices[tri, :2]
        i, j = tri[(slot+1) % 3], tri[(slot+2) % 3]
        if (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0]) < 0:
            i, j = j, i
        yield face, (i, j), (tuple(vertices[i, :2]), tuple(vertices[j, :2])), neighbours[face, slot] >= 0


def selected_boundary(vertices, triangles, neighbours, active):
    """Scan the complete disk mesh when reconstructing the reference perimeter."""
    for lo, hi in batches(len(triangles)):
        block = neighbours[lo:hi]
        cuts = block < 0
        internal = ~cuts
        cuts[internal] = active[block[internal]]
        faces, slots = np.nonzero((~active[lo:hi, None]) & cuts)
        yield from _boundary_edges(vertices, triangles, neighbours, 3*(lo+faces) + slots)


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

    def boundary(self, trial_faces=None):
        """Read this cut or preview a proposed subdivision before committing it.

        The trial already has its mask set. It must leave the cached keys
        intact: one new unmatched edge causes the entire proposal to roll back.
        """
        slots = self.slots
        if trial_faces is not None and len(trial_faces):
            slots = {key for key in slots if not self.active[key // 3]}
            for lo, hi in batches(len(trial_faces)):
                slots.update(self._exposed_slots(trial_faces[lo:hi]).tolist())
        yield from _boundary_edges(self.vertices, self.triangles, self.neighbours, sorted(slots))

    def checked_area(self, polygon_area, tolerance):
        """Re-sum only when cancellation could hide a small remaining component."""
        if abs(float(self.area) - polygon_area) > tolerance:
            # Subtracting nearly the entire source tile can lose the area of a
            # tiny remainder. A direct sum settles whether geometry is valid
            # at the existing tolerance, without relaxing that tolerance.
            self.area = inactive_area(self.vertices, self.triangles, self.active)
            self.area_rescans += 1
        return self.area
