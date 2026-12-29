"""First outward intersection of a frozen-coefficient trajectory with a boundary."""
import math

import numpy as np
import vtk


def _expand(counts):
    """Return the source row and local offset for each repeated item."""
    rows = np.repeat(np.arange(len(counts)), counts)
    return rows, np.arange(len(rows)) - (np.cumsum(counts)-counts)[rows]


def _bins(first, shape, counts, size):
    """Enumerate every grid bin in each inclusive box, with z varying fastest."""
    rows, index = _expand(counts)
    index, z = np.divmod(index, shape[rows, 2])
    x, y = np.divmod(index, shape[rows, 1])
    base = (first[:, 0]*size + first[:, 1])*size + first[:, 2]
    return rows, base[rows] + (x*size + y)*size + z


def _reachable(boundary, faces, start, velocity, target, width):
    """Conservative plane test, using the same unnormalized normals as the solver."""
    n = boundary.normals[faces]
    rel = start - boundary.face_origins[faces]

    def magnitude(a):
        return np.abs(np.einsum("ij,ij->i", n, a))

    # Normal speed stays between its initial and equilibrium values, even
    # when the particle turns around during the step.
    travel = width * np.maximum(magnitude(velocity), magnitude(target))
    # Allow for cancellation in the projections and for the scalar solver's
    # near-plane tolerance. Only a strict separation can rule out contact.
    scale = np.abs(rel) + width[:, None]*(np.abs(velocity) + np.abs(target))
    error = 64*np.finfo(float).eps*np.einsum("ij,ij->i", np.abs(n), scale)
    return ~(magnitude(rel) > travel + boundary.normal_tol[faces] + error)


class CurveIndex:
    """Index triangle bounds in the existing grid to skip unnecessary VTK queries."""

    # Limit permanent bin entries and temporary per-batch candidate pairs.
    MAX_ENTRIES = 1_000_000
    MAX_PAIRS = 262_144
    BATCH_SIZE = 8192

    def __init__(self, a, b, c):
        # Views of the same vertex array as face_origins. Do not build any
        # extra arrays for chord tracking or individual rebounds.
        self.vertices = (a, b, c) if len(a) <= self.MAX_ENTRIES else None
        self.offsets = None

    def _build(self, grid):
        a, b, c = self.vertices
        self.vertices = None
        lower = np.minimum(np.minimum(a, b), c)
        upper = np.maximum(np.maximum(a, b), c)
        first = grid.bins(lower)
        shape = grid.bins(upper) - first + 1
        counts = shape.prod(axis=1)
        if counts.sum(dtype=np.int64) > self.MAX_ENTRIES:
            return
        self.lower, self.upper = lower, upper
        faces, bins = _bins(first, shape, counts, grid.size)
        self.faces = faces[np.argsort(bins)]
        self.offsets = np.empty(grid.size**3+1, dtype=np.intp)
        self.offsets[0] = 0
        np.cumsum(np.bincount(bins, minlength=grid.size**3), out=self.offsets[1:])

    def candidates(self, boundary, lower, upper, start, velocity, target, width):
        grid = boundary.grid
        if self.vertices is not None and len(lower) >= 8:
            self._build(grid)
        if self.offsets is None or len(lower) < 8:
            return grid.candidates(lower, upper)

        keep = np.empty(len(lower), dtype=bool)
        for i in range(0, len(lower), self.BATCH_SIZE):
            s = slice(i, i+self.BATCH_SIZE)
            keep[s] = self._mask(boundary, lower[s], upper[s], start[s], velocity[s], target[s], width[s])
        return np.flatnonzero(keep)

    def _mask(self, boundary, lower, upper, start, velocity, target, width):
        grid = boundary.grid
        first = grid.bins(lower)
        shape = grid.bins(upper) - first + 1
        counts = shape.prod(axis=1)
        # Long trajectories go straight to VTK. For short ones include all
        # intermediate bins, even if neither endpoint is in an occupied bin.
        keep = counts > 8
        rows, bins = _bins(first, shape, np.where(keep, 0, counts), grid.size)
        begin = self.offsets[bins]
        lengths = self.offsets[bins+1] - begin
        if lengths.sum(dtype=np.int64) > self.MAX_PAIRS:
            keep[rows[lengths > 0]] = True
            return keep

        entries, offset = _expand(lengths)
        face = self.faces[begin[entries]+offset]
        particle = rows[entries]
        overlap = np.all((self.lower[face] <= upper[particle]) &
                         (self.upper[face] >= lower[particle]), axis=1)
        p, f = particle[overlap], face[overlap]
        if len(p):
            possible = _reachable(boundary, f, start[p], velocity[p], target[p], width[p])
            keep[p[possible]] = True
        return keep


def _bounds(start, end, velocity, target, tau, width, tol):
    """Include coordinate extrema even if both endpoints share an empty grid bin."""
    lower, upper = np.minimum(start, end), np.maximum(start, end)
    rows, axes = np.nonzero(((velocity > 0) & (target < 0)) |
                            ((velocity < 0) & (target > 0)))
    if rows.size:
        v, u = velocity[rows, axes], target[rows, axes]
        ratio = -v/u
        turn = tau[rows]*np.log1p(ratio)
        # For small ratios the two terms nearly cancel. The initial
        # velocity times the turning time bounds the excursion instead.
        excursion = np.where(ratio < 1e-3, v*turn, u*turn + tau[rows]*v)
        pos = start[rows, axes] + excursion
        inside = turn < width[rows]
        ix = rows[inside], axes[inside]
        lower[ix] = np.minimum(lower[ix], pos[inside])
        upper[ix] = np.maximum(upper[ix], pos[inside])
    return lower-tol, upper+tol


def _displacement(t, v, target, tau):
    """Exponential step for either a normal projection or the full position."""
    z = t/tau
    if z < 1e-4:
        drift = z*(.5-z/6+z*z/24)
        return t*(v + drift*(target-v))
    return t*target - tau*math.expm1(-z)*(v-target)


def _outward_time(distance, v, target, tau, width, tol):
    """Root on the increasing part of the signed distance (fluid side negative)."""
    if v <= 0 and target <= 0:
        return None
    low, high = 0., width
    if v < 0:
        low = tau*math.log1p(-v/target)
    elif target < 0:
        high = min(width, tau*math.log1p(-v/target))
    if low >= high:
        return None
    near = distance + _displacement(low, v, target, tau)
    far = distance + _displacement(high, v, target, tau)
    if near > tol or far < -tol:
        return None
    if far-near <= tol:
        # Prevent tiny outward increments from accumulating past a wall.
        if low == 0 and far > .5*tol and far > near:
            return 0.
        return None
    if near >= 0:
        return low
    if far <= 0:
        return high
    # Only bracketed plane crossings reach this loop. Keep the time precision
    # even at low normal speed, where a distance tolerance alone is ambiguous.
    for _ in range(55):
        mid = (low+high)*.5
        if distance + _displacement(mid, v, target, tau) < 0:
            low = mid
        else:
            high = mid
    return (low+high)*.5


def stop_at_curve(boundary, start, end, velocity, target, tau, width, tangent_face):
    """Shorten end in place to each first contact. Return face and elapsed fraction."""
    count = len(start)
    faces, fraction = np.full(count, -1), np.full(count, np.inf)
    tau = np.broadcast_to(tau, (count, 1))[:, 0]
    width = np.broadcast_to(width, (count, 1))[:, 0]
    tol = boundary.hit_tolerance
    lower, upper = _bounds(start, end, velocity, target, tau, width, tol)
    candidates = boundary.curves.candidates(boundary, lower, upper, start, velocity, target, width)
    if not len(candidates):
        return faces, fraction
    cells = vtk.vtkIdList()
    mesh = boundary.locator.GetDataSet()
    cell = vtk.vtkGenericCell()
    sub, dist2 = vtk.reference(0), vtk.reference(0.)
    closest, pcoords, weights = [0.]*3, [0.]*3, [0.]*3
    box = [0.]*6
    for i in candidates:
        x0, y0, z0 = lower[i].tolist()
        x1, y1, z1 = upper[i].tolist()
        boundary.locator.FindCellsWithinBounds((x0, x1, y0, y1, z0, z1), cells)
        best = math.inf
        relax, span = float(tau[i]), float(width[i])
        for j in range(cells.GetNumberOfIds()):
            face = cells.GetId(j)
            if face == tangent_face:
                continue
            # The locator returns whole buckets, including unrelated faces.
            mesh.GetCellBounds(face, box)
            if (box[0] > x1 or box[1] < x0 or box[2] > y1 or box[3] < y0 or
                    box[4] > z1 or box[5] < z0):
                continue
            n = boundary.normals[face]
            t = _outward_time(float(n @ (start[i]-boundary.face_origins[face])),
                              float(n @ velocity[i]), float(n @ target[i]), relax, span,
                              boundary.normal_tol[face])
            if t is None or t >= best:
                continue
            point = start[i] + _displacement(t, velocity[i], target[i], relax)
            mesh.GetCell(face, cell)
            state = cell.EvaluatePosition(point, closest, sub, pcoords, dist2, weights)
            if state < 0 or (state == 0 and float(dist2) > tol*tol):
                continue
            best = t
            faces[i], fraction[i], end[i] = face, t/span, point
    return faces, fraction
