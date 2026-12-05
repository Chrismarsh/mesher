"""Use the circumdisk of an owned face to narrow the initial repair band.

For separated, fixed sites an opposite-side point cannot invalidate a triangle
whose circumdisk lies strictly on this side of the separator (Chen et al.).
Tile halos and adaptive refinement violate the fixed-site assumptions. This
screen only chooses an initial candidate. Existing checks and constrained
cavity growth still decide whether the mesh can be joined.
"""

import numpy as np
from shapely import STRtree, box


class CircumdiskScreen:
    def __init__(self, domain, constraints):
        # Near streams and the physical perimeter (including hole rings) use
        # the original band. A circle test cannot decide constrained visibility.
        self.features = STRtree([domain.boundary, *constraints])
        self.faces_preserved = 0

    def clear_of_seam(self, pts, axis, seam):
        """Return a conservative mask for one block of owned band triangles."""
        retained = np.zeros(len(pts), dtype=bool)
        origin = pts[:, 0]
        with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
            edges = pts[:, 1:] - origin[:, None]
            span = np.max(np.abs(edges), axis=(1, 2))
            # Translate and scale before solving the two circumcentre equations.
            # Flat triangles have a poorly determined circle and must stay active.
            u, v = (edges / span[:, None, None]).transpose(1, 0, 2)
            cross = u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0]
            eps = np.finfo(float).eps
            ids = np.flatnonzero(np.abs(cross) > np.sqrt(eps))
            if not len(ids):
                return retained
            u, v = u[ids], v[ids]
            u2, v2 = (u*u).sum(axis=1), (v*v).sum(axis=1)
            offset = np.column_stack((u2*v[:, 1] - v2*u[:, 1],
                                      v2*u[:, 0] - u2*v[:, 0]))
            offset *= (span[ids] / (2*cross[ids]))[:, None]
            radius = np.hypot(offset[:, 0], offset[:, 1])
            # Pad outwards for both projected-coordinate roundoff and the
            # circumcentre solve's sensitivity to a small determinant.
            magnitude = np.maximum(1., np.max(np.abs(origin[ids]), axis=1))
            padding = 64*eps*(magnitude + (span[ids] + radius)/np.abs(cross[ids]))
            radius += padding
            distance = np.abs((origin[ids, axis] - seam) + offset[:, axis])
            center = origin[ids] + offset
            lower, upper = center - radius[:, None], center + radius[:, None]
            clear = (distance > radius) & np.isfinite(lower).all(axis=1) & np.isfinite(upper).all(axis=1)
        ids = ids[clear]
        if len(ids):
            # Use enclosing squares as a cheap conservative filter. A false
            # intersection only sends a few more faces to the regular solver.
            bounds = box(*lower[clear].T, *upper[clear].T)
            touching, _ = self.features.query(bounds, predicate='intersects')
            retained[ids] = True
            retained[ids[touching]] = False
            self.faces_preserved += int(np.count_nonzero(retained))
        return retained
