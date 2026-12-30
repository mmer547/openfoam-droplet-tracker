"""Particle-centre collision surfaces for triangulated OpenFOAM walls."""
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from track_particles import Boundaries, sample_surface


class SlidingWall(Boundaries):
    """Keep sustained contact when a second wall is hit in the same step."""

    def after_rebound(self, face, pos, velocity, equilibrium, tau, remaining, report, *, curved=True):
        normal = self.normals[face]/np.linalg.norm(self.normals[face])
        if (tau is not None and remaining > 0 and abs(velocity @ normal)*remaining <= self.hit_tolerance
                and equilibrium @ normal > 0):
            equilibrium = equilibrium - (equilibrium @ normal)*normal
            velocity = velocity - (velocity @ normal)*normal
        return super().after_rebound(face, pos, velocity, equilibrium, tau, remaining, report,
                                     curved=curved)


def contact_boundaries(patches, walls, outlets, args, model, **options):
    """Build one diameter's contact geometry without changing the gas field."""
    if model not in ("radius-slide", "radius", "finite-radius-mitre", "redraw", "point-slide"):
        raise ValueError(f"未対応の壁面処理です ({model})。")
    contact = patches
    if model != "point-slide":
        try:
            inset = inset_patches(patches, walls, args.diameter/2, faceted=model != "finite-radius-mitre")
        except (ValueError, np.linalg.LinAlgError) as exc:
            raise ValueError(f"粒径 {args.diameter*1e6:g} µm の接触面を作成できません。"
                             f"流路の幅、格子形状、粒径を確認してください。({exc})") from exc
        if model != "redraw":
            contact = inset
        if args.patch:
            inlet = inset[args.patch]

            def sampler(mesh, count, rng):
                return sample_inlet(mesh, inlet, count, rng, sample_surface)

            args.inlet_sampler = sampler
    boundary = SlidingWall if model in ("radius-slide", "point-slide") else Boundaries
    result = boundary(contact, walls, outlets, **options)
    if model == "radius-slide":
        # Resolve the first bounce, then treat repeated flights below 0.1%
        # of the particle radius as sustained contact.
        result.slide_tolerance = 1e-3 * args.diameter/2
    return result


def _faceted_shift(xyz, triangles, normals, offset, radius):
    """Find a common inward direction and clear every incident wall plane.

    The intersection of exact offset planes need not exist for a triangulated
    curved surface. Keep openings fixed in their normal direction and allow
    extra clearance at wall creases. This does not test non-adjacent faces.
    """
    wall = offset < 0
    constraints = np.zeros((len(xyz), 3, 3))
    openings = normals[~wall]
    for corner in triangles[~wall].T:
        np.add.at(constraints, corner, openings[:, :, None]*openings[:, None, :])
    tangent = np.eye(3) - np.linalg.pinv(constraints, hermitian=True) @ constraints
    ids = triangles[wall].ravel()
    planes = np.repeat(normals[wall], 3, axis=0)
    projected = np.einsum("ijk,ik->ij", tangent[ids], planes)
    direction = np.zeros_like(xyz)
    np.add.at(direction, ids, projected)
    direction /= np.maximum(1, np.bincount(ids, minlength=len(xyz)))[:, None]

    def dot(a, b):
        return np.einsum("ij,ij->i", a, b)

    # Frank-Wolfe steps toward the minimum-norm convex combination of
    # incident normals. The last scaling enforces feasibility even if the
    # minimum has not been reached within the iteration budget.
    for _ in range(32):
        distance = dot(direction[ids], projected)
        minimum = np.full(len(xyz), np.inf)
        np.minimum.at(minimum, ids, distance)
        worst = distance == minimum[ids]
        vertices, first = np.unique(ids[worst], return_index=True)
        delta = projected[worst][first] - direction[vertices]
        step = -dot(direction[vertices], delta)/np.maximum(dot(delta, delta), 1e-30)
        direction[vertices] += np.clip(step, 0., 1.)[:, None]*delta
    minimum = np.full(len(xyz), np.inf)
    np.minimum.at(minimum, ids, dot(direction[ids], planes))
    invalid = np.flatnonzero(minimum <= 1e-10)
    if len(invalid):
        raise ValueError(f"壁面を内側に移動できない頂点が {len(invalid)} 個あります。"
                         f"先頭の位置 [m] {xyz[invalid[0]]}。壁面の重なりと開口部を確認してください。")
    return -radius*direction/minimum[:, None]


def _spread_rim_shift(xyz, triangles, normals, shift, radius):
    """Move planar interior vertices along their plane with a nearby rim.

    A thin first row of triangles can invert when only the rim moves.
    Leave creases fixed and taper the extra displacement over two radii.
    """
    plane = np.zeros_like(xyz)
    planar = np.ones(len(xyz), dtype=bool)
    for corner in triangles.T:
        plane[corner] = normals
    for corner in triangles.T:
        np.logical_and.at(planar, corner, np.linalg.norm(plane[corner]-normals, axis=1) < 1e-9)
    edges = np.vstack([triangles[:, [i, j]] for i, j in ((0, 1), (1, 2), (2, 0))])
    edges = edges[planar[edges[:, 0]] != planar[edges[:, 1]]]
    interior, rim = np.where(planar[edges[:, :1]], edges, edges[:, ::-1]).T
    distance = np.linalg.norm(xyz[interior]-xyz[rim], axis=1)
    order = np.argsort(distance)
    vertices, first = np.unique(interior[order], return_index=True)
    closest = order[first]
    delta = shift[rim[closest]] - shift[vertices]
    n = plane[vertices]
    delta -= np.sum(delta*n, axis=1)[:, None]*n
    shift[vertices] += np.maximum(0., 1-distance[closest]/(2*radius))[:, None]*delta


def _collapse(xyz, moved, triangles, normals, area):
    # Two simultaneous edge reversals can leave the face normal unchanged.
    for i, j in ((0, 1), (1, 2), (2, 0)):
        left, right = triangles[:, i], triangles[:, j]
        if np.any(np.einsum("ij,ij->i", xyz[right]-xyz[left], moved[right]-moved[left]) <= 0):
            return "edge"
    a, b, c = moved[triangles].transpose(1, 0, 2)
    if np.any(np.einsum("ij,ij->i", np.cross(b-a, c-a), normals) <= 1e-10*area):
        return "triangle"
    return None


def inset_patches(patches, walls, radius, *, faceted=False):
    """Offset wall planes only. Join adjacent planes with a sharp mitre.

    This is conservative at a re-entrant corner, where an exact swept sphere
    would follow a circular arc. Keep the flow mesh and displayed walls intact.
    """
    if not np.isfinite(radius) or radius < 0:
        raise ValueError("A finite, non-negative radius is required")
    if not walls or not radius:
        return patches
    if not set(walls) <= patches.keys():
        raise ValueError("Unknown wall patch")
    points, faces, offsets = [], [], []
    base = 0
    for name, mesh in patches.items():
        if not mesh.GetNumberOfPolys():
            continue
        if mesh.GetPolys().GetNumberOfConnectivityIds() != 3*mesh.GetNumberOfPolys():
            raise ValueError("Triangulate boundary patches before applying wall offsets")
        xyz = vtk_to_numpy(mesh.GetPoints().GetData())
        cells = vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1, 3)
        points.append(xyz)
        faces.append(base + cells)
        offsets.append(np.full(len(cells), -radius if name in walls else 0.))
        base += len(xyz)
    # OpenFOAM duplicates shared vertices across patches. Solve all incident
    # plane constraints together so edges at walls and openings remain sealed.
    xyz, ids = np.unique(np.vstack(points).astype(float), axis=0, return_inverse=True)
    ids = ids.reshape(-1)
    triangles = ids[np.vstack(faces)]
    a, b, c = xyz[triangles].transpose(1, 0, 2)
    n = np.cross(b-a, c-a)
    area = np.linalg.norm(n, axis=1)
    if np.any(area == 0):
        raise ValueError("Degenerate boundary triangle")
    n /= area[:, None]
    offset = np.concatenate(offsets)
    if faceted:
        shift = _faceted_shift(xyz, triangles, n, offset, radius)
    else:
        matrix = np.zeros((len(xyz), 3, 3))
        rhs = np.zeros_like(xyz)
        for corner in triangles.T:
            np.add.at(matrix, corner, n[:, :, None]*n[:, None, :])
            np.add.at(rhs, corner, n*offset[:, None])
        shift = (np.linalg.pinv(matrix, hermitian=True) @ rhs[..., None])[..., 0]
    moved = xyz + shift
    collapsed = _collapse(xyz, moved, triangles, n, area)
    if faceted and collapsed:
        _spread_rim_shift(xyz, triangles, n, shift, radius)
        moved = xyz + shift
        collapsed = _collapse(xyz, moved, triangles, n, area)
    if collapsed:
        raise ValueError(f"Radius collapses or reverses a boundary {collapsed}")
    residual = np.einsum("ijk,ik->ij", shift[triangles], n) - offset[:, None]
    if faceted:
        residual[offset < 0] = np.maximum(0., residual[offset < 0])
    if np.max(np.abs(residual)) > 1e-7*radius:
        raise ValueError("Incompatible wall planes at a shared vertex")

    result = patches.copy()
    start = 0
    for name, mesh in patches.items():
        if not mesh.GetNumberOfPolys():
            continue
        stop = start + mesh.GetNumberOfPoints()
        vertices = vtk.vtkPoints()
        vertices.SetData(numpy_to_vtk(moved[ids[start:stop]], deep=True))
        result[name] = vtk.vtkPolyData()
        result[name].ShallowCopy(mesh)
        result[name].SetPoints(vertices)
        start = stop
    return result


def sample_inlet(original, inset, count, rng, sample):
    """Keep original IDs/positions if admissible. Redraw only overlapping drops."""
    xyz = sample(original, count, rng)
    locator = vtk.vtkStaticCellLocator()
    locator.SetDataSet(inset)
    locator.BuildLocator()
    tol = 64*np.finfo(float).eps*original.GetLength()
    closest, cell = [0.]*3, vtk.vtkGenericCell()
    near, sub, dist2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
    invalid = [i for i, p in enumerate(xyz) if not locator.FindClosestPointWithinRadius(
        p, tol, closest, cell, near, sub, dist2)]
    if invalid:
        xyz[invalid] = sample(inset, len(invalid), rng)
    return xyz
