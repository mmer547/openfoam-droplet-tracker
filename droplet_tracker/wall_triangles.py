"""Triangulate warped OpenFOAM wall polygons for geometric contact queries."""
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy


def _areas(points, faces):
    a, b, c = points[faces].transpose(1, 0, 2)
    return np.cross(b-a, c-a)


def _unfold(points, faces):
    """Remove a coplanar overlap only when one triangle nests inside its neighbor."""
    edges = np.vstack([faces[:, [i, (i+1) % 3]] for i in range(3)])
    _, ids, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
    pairs = np.argsort(ids.ravel())[np.cumsum(counts)[counts == 2, None] + [-2, -1]]
    left, right = (pairs % len(faces)).T
    area = _areas(points, faces)
    length = np.linalg.norm(area, axis=1)
    opposed = np.sum(area[left]*area[right], axis=1) < -(1.-1e-12)*length[left]*length[right]
    changed = set()
    for i, j in pairs[opposed]:
        u, v = edges[i]
        if not np.array_equal(edges[j], [v, u]):
            continue
        a, b = i % len(faces), j % len(faces)
        if a in changed or b in changed:
            continue
        w = faces[a, (i//len(faces)+2) % 3]
        z = faces[b, (j//len(faces)+2) % 3]
        if w == z or np.any(np.all(edges == [w, z], axis=1) | np.all(edges == [z, w], axis=1)):
            continue
        if np.linalg.norm(np.cross(area[a], area[b])) > 1e-12*length[a]*length[b]:
            continue
        # The new triangles must tile the signed difference with the same
        # orientation. A baffle or a partial overlap fails this test.
        replacement = np.array([[w, u, z], [w, z, v]])
        total = area[a] + area[b]
        if np.all(_areas(points, replacement) @ total > 0):
            faces[[a, b]] = replacement
            changed.update((a, b))


def wall_triangles(surface, triangulate):
    """Improve steeply tilted splits and remove nested coplanar folds."""
    if not surface.GetNumberOfPolys():
        return triangulate(surface)
    tagged = vtk.vtkPolyData()
    tagged.ShallowCopy(surface)
    labels = numpy_to_vtk(np.arange(surface.GetNumberOfCells()), deep=True)
    labels.SetName("_wall_polygon_id")
    tagged.GetCellData().AddArray(labels)
    mesh = triangulate(tagged)
    if not mesh.GetNumberOfPolys():
        return mesh
    source = vtk_to_numpy(mesh.GetCellData().GetArray(labels.GetName())).copy()
    mesh.GetCellData().RemoveArray(labels.GetName())
    points = vtk_to_numpy(mesh.GetPoints().GetData()).astype(float, copy=False)
    faces = vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1, 3).copy()
    area = _areas(points, faces)
    normal = np.zeros((surface.GetNumberOfCells(), 3))
    np.add.at(normal, source, area)
    normal /= np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-30)
    cosine = np.sum(normal[source]*area, axis=1)/np.maximum(np.linalg.norm(area, axis=1), 1e-30)
    # Reconsider triangles inclined by more than 60° to the area-weighted
    # polygon normal. At an opening they can lie in the opening plane.
    for cell in np.unique(source[cosine < .5]):
        polygon = surface.GetCell(int(cell))
        vertices = np.array([polygon.GetPointId(i) for i in range(polygon.GetNumberOfPoints())])
        rows = np.flatnonzero(source == cell)
        if len(vertices) != len(rows)+2:
            continue
        # Preserve the polygon perimeter. A positive projected area for
        # every triangle excludes fans running outside a concave polygon.
        best = max(0., cosine[rows].min())
        for start in range(len(vertices)):
            order = np.roll(vertices, start)
            fan = np.column_stack((np.full(len(rows), order[0]), order[1:-1], order[2:]))
            vectors = _areas(points, fan)
            score = np.min((vectors @ normal[cell])/np.maximum(np.linalg.norm(vectors, axis=1), 1e-30))
            if score > best:
                faces[rows] = fan
                best = score
    _unfold(points, faces)
    cells = vtk.vtkCellArray()
    cells.SetData(3, numpy_to_vtk(faces.ravel(), deep=True))
    mesh.SetPolys(cells)
    return mesh
