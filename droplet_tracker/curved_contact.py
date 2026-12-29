"""First outward intersection of a frozen-coefficient trajectory with a boundary."""
import math

import numpy as np
import vtk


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
    cells = vtk.vtkIdList()
    mesh = boundary.locator.GetDataSet()
    cell = vtk.vtkGenericCell()
    sub, dist2 = vtk.reference(0), vtk.reference(0.)
    closest, pcoords, weights = [0.]*3, [0.]*3, [0.]*3
    box = [0.]*6
    for i in boundary.grid.candidates(lower, upper):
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
