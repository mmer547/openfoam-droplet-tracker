import unittest
from types import SimpleNamespace

import numpy as np
import vtk

from droplet_tracker.finite_wall import SlidingWall, contact_boundaries, inset_patches, sample_inlet
from droplet_tracker.wall_triangles import wall_triangles
from track_particles import Boundaries, sample_surface, triangles


def duct():
    # VTK planes face the exterior of a 2 x 1 x 1 duct.
    def plane(origin, point1, point2):
        source = vtk.vtkPlaneSource()
        source.SetOrigin(*origin)
        source.SetPoint1(*point1)
        source.SetPoint2(*point2)
        source.Update()
        return triangles(source.GetOutput())

    return dict(inlet=plane((0, 0, 0), (0, 0, 1), (0, 1, 0)),
                outlet=plane((2, 0, 0), (2, 1, 0), (2, 0, 1)),
                bottom=plane((0, 0, 0), (2, 0, 0), (0, 0, 1)),
                top=plane((0, 1, 0), (0, 1, 1), (2, 1, 0)),
                front=plane((0, 0, 0), (0, 1, 0), (2, 0, 0)),
                back=plane((0, 0, 1), (2, 0, 1), (0, 1, 1)))


class WallTriangleTests(unittest.TestCase):
    @staticmethod
    def surface(vertices, rings):
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for point in vertices:
            points.InsertNextPoint(*point)
        cells = vtk.vtkCellArray()
        for ring in rings:
            cells.InsertNextCell(len(ring), ring)
        mesh = vtk.vtkPolyData()
        mesh.SetPoints(points)
        mesh.SetPolys(cells)
        return mesh

    def test_warped_pentagon_keeps_wall_off_opening(self):
        # Three vertices at x=0 form the rim, not a face across the inlet.
        vertices = [(0, 0, 0), (0, .017, -.34), (0, .245, -.5),
                    (.4, .245, -.5), (.4, 0, 0)]
        raw = self.surface(vertices, [range(5)])
        wall = wall_triangles(raw, triangles)
        self.assertEqual(wall.GetNumberOfCells(), 3)
        self.assertEqual(raw.GetNumberOfCells(), 1)
        self.assertEqual(raw.GetCellData().GetNumberOfArrays(), 0)
        for i in range(3):
            self.assertGreater(wall.GetCell(i).GetBounds()[1], 0.)

    def test_nested_opposite_faces_preserve_signed_area(self):
        vertices = [(0, 0, 0), (2, 0, 0), (1, 2, 0), (1, .5, 0)]
        raw = self.surface(vertices, [[0, 1, 2], [1, 0, 3]])
        wall = wall_triangles(raw, triangles)
        areas = []
        for i in range(2):
            face = wall.GetCell(i)
            a, b, c = np.array([wall.GetPoint(face.GetPointId(j)) for j in range(3)])
            areas.append(np.cross(b-a, c-a)[2]/2)
        self.assertGreater(min(areas), 0.)
        self.assertAlmostEqual(sum(areas), 1.5)

    def test_opposing_baffle_is_not_removed(self):
        raw = self.surface([(0, 0, 0), (2, 0, 0), (1, 2, 0)], [[0, 1, 2], [1, 0, 2]])
        wall = wall_triangles(raw, triangles)
        with self.assertRaisesRegex(ValueError, "頂点が 3 個.*位置"):
            inset_patches({"wall": wall}, {"wall"}, .01, faceted=True)


class FiniteWallTests(unittest.TestCase):
    def setUp(self):
        self.original = duct()
        self.walls = set(self.original) - {"inlet", "outlet"}
        self.inset = inset_patches(self.original, self.walls, .1)

    def test_contact_and_openings(self):
        for r in (.1, .05, 0.):
            surfaces = inset_patches(self.original, self.walls, r)
            boundary = Boundaries(surfaces, self.walls, {"outlet"})
            start = np.array([[1., .5, .5]]*3)
            end = np.array([[1., 1., .5], [3., .5, .5], [1., .5, 0.]])
            patches, fraction = boundary.hits(start, end)
            self.assertEqual([boundary.names[i] for i in patches], ["top", "outlet", "front"])
            np.testing.assert_allclose(fraction, [1-2*r, .5, 1-2*r], atol=1e-12, rtol=0)
            self.assertEqual(boundary.count_enclosed(start), 3)
        self.assertEqual(self.original["top"].GetBounds(), (0., 2., 1., 1., 0., 1.))

    def test_rebound_uses_inset_plane_for_next_contact(self):
        b = Boundaries(self.inset, self.walls, {"outlet"}, restitution=.5)
        faces, _ = b.first_faces(np.array([[1., .5, .5]]), np.array([[1., 1., .5]]))
        hits = []
        pos, speed, active = b.after_rebound(
            faces[0], np.array([1., .9, .5]), np.array([0., 2., 0.]), None, None, 1.,
            lambda patch, left, xyz: hits.append((b.names[patch], xyz[1])))
        self.assertTrue(active)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0][0], "bottom")
        self.assertAlmostEqual(hits[0][1], .1)
        np.testing.assert_allclose(pos, [1., .2, .5])
        np.testing.assert_allclose(speed, [0., .5, 0.])

    def test_only_overlapping_seeds_are_replaced(self):
        inlet = self.original["inlet"]
        old = sample_surface(inlet, 512, np.random.default_rng(42))
        ok = ((old[:, 1:] >= .1) & (old[:, 1:] <= .9)).all(axis=1)
        self.assertTrue(ok.any() and not ok.all())
        new = sample_inlet(inlet, self.inset["inlet"], 512, np.random.default_rng(42), sample_surface)
        np.testing.assert_array_equal(new[ok], old[ok])
        self.assertTrue((new[:, 0] == 0).all())
        self.assertTrue(((new[:, 1:] >= .1) & (new[:, 1:] <= .9)).all())

    def test_reject_invalid_and_blocked_duct(self):
        for r in (-1., np.nan, .5, .6):
            with self.assertRaises(ValueError):
                inset_patches(self.original, self.walls, r)

    def test_faceted_preserves_openings(self):
        surfaces = inset_patches(self.original, self.walls, .1, faceted=True)
        for name, mesh in surfaces.items():
            np.testing.assert_allclose(mesh.GetBounds(), self.inset[name].GetBounds(),
                                       atol=1e-12, rtol=0)

    def test_thin_row_at_opening_moves_with_rim(self):
        inlet = self.original["inlet"]
        cells = vtk.vtkCellArray()
        for i in range(inlet.GetNumberOfCells()):
            face = inlet.GetCell(i)
            ids = [face.GetPointId(k) for k in range(3)]
            # Split the triangle along the bottom rim around an interior
            # vertex closer to the wall than the droplet radius.
            if sum(inlet.GetPoint(k)[1] == 0 for k in ids) == 2:
                points = np.array([inlet.GetPoint(k) for k in ids])
                corner = np.argmin(np.linalg.norm(points-points.mean(axis=0), axis=1))
                center = inlet.GetPoints().InsertNextPoint(.91*points[corner]+.09*points.mean(axis=0))
                for a, b in zip(ids, ids[1:]+ids[:1]):
                    cells.InsertNextCell(3, [a, b, center])
            else:
                cells.InsertNextCell(3, ids)
        inlet.SetPolys(cells)
        moved = inset_patches(self.original, self.walls, .1, faceted=True)
        self.assertGreater(moved["inlet"].GetPoint(center)[1], .1)
        np.testing.assert_allclose(moved["inlet"].GetBounds(), (0., 0., .1, .9, .1, .9))
        with self.assertRaisesRegex(ValueError, "collapses"):
            inset_patches(self.original, self.walls, .5, faceted=True)

    def test_elastic_micro_bounces_converge_without_sticking(self):
        args = SimpleNamespace(diameter=1e-6, patch=None)
        b = contact_boundaries(self.original, self.walls, {"outlet"}, args, "radius-slide",
                               restitution=1., tangential_damping=0.)
        pos = np.array([.4, 1.-args.diameter/2, .3])
        faces, _ = b.first_faces(pos[None, :]-[0., .01, 0.], pos[None, :]+[0., .01, 0.])
        hits = []
        end, speed, active = b.after_rebound(
            faces[0], pos, np.array([1., .001, 0.]), np.array([1., .2, 0.]), 3e-6, .001,
            lambda patch, left, xyz: hits.append((b.names[patch], left)))
        self.assertTrue(active)
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0][0], "top")
        self.assertLess(hits[0][1], .001)
        np.testing.assert_allclose(end, [.401, pos[1], .3], atol=1e-12, rtol=0)
        np.testing.assert_allclose(speed, [1., 0., 0.], atol=1e-12)

    def test_slide_does_not_cross_nearly_coplanar_neighbor(self):
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for p in [(0., 1.1, 0.), (1., 1., 1.), (1., 1., 0.), (2., .8999999, 0.)]:
            points.InsertNextPoint(*p)
        mesh = vtk.vtkPolyData()
        mesh.SetPoints(points)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3, [0, 1, 2])
        cells.InsertNextCell(3, [2, 1, 3])
        mesh.SetPolys(cells)
        b = SlidingWall({"wall": mesh}, {"wall"}, set())
        b.slide_tolerance = 5e-10
        hits = []
        end, _, active = b.after_rebound(
            0, np.array([.7000000000000002, 1.03, .2]), np.array([1., -.099999, 0.]),
            np.array([1.02, .1, 0.]), 3e-6, .4, lambda *event: hits.append(event))
        self.assertTrue(active)
        self.assertTrue(hits)
        self.assertGreater(end[0], 1.)
        self.assertLessEqual(end[1], 1.-.1000001*(end[0]-1.) + b.hit_tolerance)

    def test_sustained_wall_contact_at_cyclone_inlet_corner(self):
        b = SlidingWall(self.inset, self.walls, {"outlet"})
        pos = np.array([.39327199, .9, .1 + 8.182621e-7])
        faces, _ = b.first_faces(pos[None, :], pos[None, :] + [0., .01, 0.])
        velocity = np.array([-3.695124e-5, 0., .0019527])
        equilibrium = np.array([-2.679065e-5, 1.008153e-6, -.28577825])
        hits = []
        end, speed, active = b.after_rebound(
            faces[0], pos, velocity, equilibrium, .02916641, .001,
            lambda patch, left, xyz: hits.append(b.names[patch]))
        self.assertTrue(active)
        self.assertTrue(hits and set(hits) == {"front"})
        self.assertLess(end[0], pos[0])
        self.assertAlmostEqual(end[1], .9, places=12)
        self.assertAlmostEqual(speed[1], 0., places=12)
        self.assertGreaterEqual(end[2], .1 - b.hit_tolerance)

    def test_irregular_curved_wall_clears_all_incident_planes(self):
        sphere = vtk.vtkSphereSource()
        sphere.SetPhiResolution(9)
        sphere.SetThetaResolution(14)
        sphere.Update()
        mesh = triangles(sphere.GetOutput())
        x, y, z = mesh.GetPoint(5)
        mesh.GetPoints().SetPoint(5, x+.025, y-.01, z)
        with self.assertRaisesRegex(ValueError, "Incompatible wall planes"):
            inset_patches({"wall": mesh}, {"wall"}, .01)
        shifted = inset_patches({"wall": mesh}, {"wall"}, .01, faceted=True)["wall"]
        for i in range(mesh.GetNumberOfCells()):
            face = mesh.GetCell(i)
            ids = [face.GetPointId(j) for j in range(3)]
            old = np.array([mesh.GetPoint(k) for k in ids])
            new = np.array([shifted.GetPoint(k) for k in ids])
            a, b, c = old
            n = np.cross(b-a, c-a)
            n /= np.linalg.norm(n)
            self.assertTrue(((old-new) @ n >= .01-1e-12).all())
