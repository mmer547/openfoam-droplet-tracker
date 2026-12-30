import csv
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from droplet_tracker.cell_point import CellPointData
from droplet_tracker.parcel_tracking import ParcelTracker
from track_particles import Boundaries, CellPointFlow, run


def two_boxes(path):
    """Two unit cubes joined at x=1, each split from its centre to its faces."""
    points = np.array([(x,y,z) for x in range(3) for y in range(2) for z in range(2)]
                      + [(.5,.5,.5), (1.5,.5,.5)])
    patches = {"inlet": [], "outlet": [], "walls": []}
    tets = []
    for cell in range(2):
        centre = 12 + cell
        for axis in range(3):
            for upper in (0, 1):
                corners = []
                for a, b in ((0,0), (1,0), (1,1), (0,1)):
                    xyz = [cell, 0, 0]
                    xyz[axis] += upper
                    xyz[(axis+1)%3] += a
                    xyz[(axis+2)%3] += b
                    corners.append(4*xyz[0] + 2*xyz[1] + xyz[2])
                for i in (1, 2):
                    face = [corners[0], corners[i], corners[i+1]]
                    if not upper:
                        face.reverse()
                    tets.append([centre, *face])
                    if axis:
                        patches["walls"].append(face)
                    elif cell+upper != 1:
                        patches["outlet" if upper else "inlet"].append(face)
    (path/"0").mkdir()
    (path/"patches").mkdir()
    np.savetxt(path/"points.dat", points)
    np.savetxt(path/"tets.dat", tets, fmt="%d")
    np.savetxt(path/"volumes.dat", [1., 1.])
    for name, faces in patches.items():
        np.savetxt(path/"patches"/(name+".dat"), faces, fmt="%d")
    np.savetxt(path/"0/U.dat", np.tile([4., 0., 0.], (len(points), 1)))
    return CellPointData(path, [0.])


class ParcelTrackingTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = two_boxes(Path(tmp.name))
        self.tracker = ParcelTracker(self.data, ["inlet", "outlet", "walls"], 2,
                                     1e-4, 1000., 1., 1e-5, [0.,0.,0.], 1.)

    def test_inward_release_crosses_multiple_cells_and_exits_once(self):
        ids = np.arange(2)
        self.tracker.release(ids, np.array([[0., .23, .56], [.5, .5, .5]]),
                             self.data, [4., 0., 0.])
        patch, fraction = self.tracker.advance(ids, .6, 0.)
        np.testing.assert_array_equal(patch, [1, 1])
        np.testing.assert_allclose(fraction*.6, [.5, .375])
        np.testing.assert_allclose(self.tracker.position(ids), [[2., .23, .56], [2., .5, .5]])

    def test_move_then_update_and_oblique_wall(self):
        ids = np.arange(2)
        self.tracker.release(ids, np.array([[.2,.3,.4], [.4,.999,.2]]), self.data, [1.,1.,0.])
        patch, fraction = self.tracker.advance(ids, .01, 0.)
        np.testing.assert_array_equal(patch, [-1, 2])
        np.testing.assert_allclose(self.tracker.position(ids), [[.21,.31,.4], [.401,1.,.2]])
        np.testing.assert_allclose(fraction, [1., .1])
        beta = 18.e-5/(1000*1e-8)*(1+(10*np.sqrt(10))**(2/3)/6)
        expected = [4-3*np.exp(-.01*beta), np.exp(-.01*beta), 0.]
        np.testing.assert_allclose(self.tracker.u[0], expected)

    def test_partial_first_step_on_shared_face(self):
        ids = np.array([0])
        self.tracker.release(ids, np.array([[1., .3, .5]]), self.data, [4.,0.,0.])
        patch, fraction = self.tracker.advance(ids, .2, .5)
        np.testing.assert_array_equal(patch, [-1])
        np.testing.assert_allclose(fraction, [1.])
        np.testing.assert_allclose(self.tracker.position(ids), [[1.4, .3, .5]])

    def test_elastic_parcel_continues_through_two_impacts_in_one_step(self):
        # Suppress gas acceleration so the exact solution is a folded straight line.
        self.tracker.update_velocity = lambda ids, dt: None
        ids = np.array([0])
        self.tracker.release(ids, np.array([[.2, .8, .4]]), self.data, [1., 3., 0.])
        events = []
        patch, fraction = self.tracker.advance(
            ids, .6, 0., [2], lambda rows, patches, at: events.extend(zip(patches, at)))
        np.testing.assert_allclose(events, [[2, .2/1.8], [2, 1.2/1.8]])
        np.testing.assert_array_equal(patch, [-1])
        np.testing.assert_allclose(fraction, 1)
        np.testing.assert_allclose(self.tracker.position(ids), [[.8, .6, .4]])
        np.testing.assert_allclose(self.tracker.u[ids], [[1., 3., 0.]])

    def test_normal_restitution_matches_both_wall_trackers(self):
        self.tracker.update_velocity = lambda ids, dt: None
        ids = np.array([0])
        surfaces = {"walls": self.data.patch_surface("walls")}
        for e, mu in ((0., 0.), (.35, 0.), (1., 0.), (.97, .09), (.5, 1.), (0., 1.)):
            with self.subTest(e=e, mu=mu):
                # A particle reaches y=1 at 0.1 s with x speed 1 m/s.
                expected_speed = [1.-mu, -2.*e, 0.]
                expected_position = [.3+.2*(1.-mu), 1.-.4*e, .4]
                self.tracker.release(ids, np.array([[.2, .8, .4]]), self.data, [1., 2., 0.])
                patch, _ = self.tracker.advance(ids, .3, 0., [2], restitution=e, tangential_damping=mu)
                np.testing.assert_array_equal(patch, [-1])
                np.testing.assert_allclose(self.tracker.u[0], expected_speed, atol=1e-14)
                np.testing.assert_allclose(self.tracker.position(ids)[0], expected_position)

                boundary = Boundaries(surfaces, {"walls"}, set(), restitution=e, tangential_damping=mu)
                faces, _ = boundary.first_faces(np.array([[.2, .8, .4]]), np.array([[.5, 1.4, .4]]))
                end, speed, live = boundary.after_rebound(
                    faces[0], np.array([.3, 1., .4]), np.array([1., 2., 0.]), None, None, .2,
                    lambda *args: self.fail("Unexpected second collision"))
                self.assertTrue(live)
                np.testing.assert_allclose(speed, expected_speed, atol=1e-14)
                np.testing.assert_allclose(end, expected_position)

    def test_default_wall_reflects_then_escapes_and_stick_is_selectable(self):
        names = ["inlet", "outlet", "walls"]
        surfaces = {name: self.data.patch_surface(name) for name in names}
        boundary = Boundaries(surfaces, {"walls"}, {"outlet"})
        self.assertEqual(boundary.status, ["boundary", "escaped", "rebounded"])
        stick = Boundaries(surfaces, {"walls"}, {"outlet"}, "stick")
        self.assertEqual(stick.status[-1], "deposited")
        faces, at = boundary.first_faces(np.array([[1.4, .8, .3]]), np.array([[1.8, 1.2, .3]]))
        np.testing.assert_allclose(at, [.5])
        pos = np.array([1.6, 1., .3])
        events = []
        # Constant tangential gas velocity, zero normal gas velocity. Drag
        # damps the reflected component during the unused part of the step.
        end, velocity, live = boundary.after_rebound(
            faces[0], pos, np.array([1., 1., 0.]), np.array([1., 0., 0.]), 1., .2,
            lambda *event: events.append(event))
        self.assertTrue(live)
        self.assertEqual(events, [])
        np.testing.assert_allclose(velocity, [1., -np.exp(-.2), 0.])
        np.testing.assert_allclose(end, [1.8, np.exp(-.2), .3])
        end, velocity, live = boundary.after_rebound(
            faces[0], pos, np.array([1., 1., 0.]), None, None, .7,
            lambda *event: events.append(event))
        self.assertFalse(live)
        self.assertEqual([e[0] for e in events], [1])
        np.testing.assert_allclose(end, [2., .6, .3])

    def test_turn_outside_empty_bin_with_individual_step_widths(self):
        b = Boundaries({"walls": self.data.patch_surface("walls")}, {"walls"}, set())
        start = np.array([[.55, .7, .3], [.55, .84, .3], [.55, .9, .3]])
        v = np.broadcast_to([0., 1., 0.], start.shape)
        tau = np.array([[1.], [.5], [.25]])
        widths = tau*1.59362426004  # All three trajectories return to the starting bin.
        end = start - v*(widths+2*tau*np.expm1(-widths/tau))
        self.assertEqual(len(b.grid.candidates(start, end)), 0)
        faces, u = b.stop_at_contact(start, end, v, -v, tau, widths, curved=True)
        np.testing.assert_array_equal(faces >= 0, [True, False, False])
        self.assertAlmostEqual(u[0]*widths[0, 0], .578316489072508, delta=1e-13)
        np.testing.assert_allclose(end[0], [.55, 1., .3], atol=1e-14, rtol=0)

    def test_first_wall_precedes_outlet_and_rebound_hits_outlet_in_same_step(self):
        # The outlet precedes the wall in patch order, but is reached later.
        patches = {name: self.data.patch_surface(name) for name in ("outlet", "walls")}
        b = Boundaries(patches, {"walls"}, {"outlet"})
        start = np.array([[1.7, .9, .3]])
        v = np.array([[1., 1., 0.]])
        end = start - np.expm1(-.5)*v
        faces, fractions = b.stop_at_contact(start, end, v, np.zeros_like(v), 1., .5, curved=True)
        self.assertEqual(b.patch_ids[faces[0]], 1)
        self.assertAlmostEqual(.5*fractions[0], -np.log(.9), delta=1e-14)
        np.testing.assert_allclose(end[0], [1.8, 1., .3], atol=1e-14, rtol=0)
        events = []
        pos, _, live = b.after_rebound(
            faces[0], end[0], .9*v[0], np.zeros(3), 1., .5*(1-fractions[0]),
            lambda patch, remaining, point: events.append((patch, .5-remaining)))
        self.assertFalse(live)
        self.assertEqual(len(events), 1)
        self.assertEqual(events[0][0], 0)
        self.assertAlmostEqual(events[0][1], -np.log(.7), delta=1e-14)
        np.testing.assert_allclose(pos, [2., .8, .3], atol=1e-14, rtol=0)

    def test_run_reflects_on_automatic_wall_and_keeps_particle_active(self):
        case = Path(self.data.directory)
        mesh = case/"constant/polyMesh"
        mesh.mkdir(parents=True)
        (mesh/"boundary").write_text("walls { type wall; }")
        seeds = case/"seeds.csv"
        seeds.write_text("x,y,z\n.3,.95,.3\n")
        flow = CellPointFlow.__new__(CellPointFlow)
        flow.sampler, flow.times = self.data, np.array([0.])
        flow.boundary_surfaces = lambda: {n: self.data.patch_surface(n) for n in ("inlet", "outlet", "walls")}
        args = SimpleNamespace(case=case/"case.foam", cell_point=True, start=0., end=.1, dt=.1,
                               tau=1., gravity=[0.,0.,0.], wall=[], outlet=["outlet"], patch=None,
                               seeds=seeds, injection_duration=0., diameter=None, initial_velocity=[1.,1.,0.],
                               output=case/"tracks.csv", flow_csv=None, track_interval=None)
        with patch("track_particles.CellPointFlow", return_value=flow):
            run(args)
        with args.output.open() as stream:
            records = list(csv.DictReader(stream))
        self.assertEqual([r["status"] for r in records], ["active", "rebounded", "active"])
        self.assertEqual(records[1]["patch"], "walls")
        self.assertAlmostEqual(float(records[1]["y"]), 1.)
        self.assertLess(float(records[-1]["y"]), 1.)
        self.assertAlmostEqual(float(records[-1]["time"]), .1)

    def test_outward_motion_from_roundoff_distance_on_wall(self):
        boundary = Boundaries({"walls": self.data.patch_surface("walls")}, {"walls"}, set())
        start = np.array([[.4, np.nextafter(1., 2.), .3]] * 2)
        faces, at = boundary.first_faces(start, np.array([[.41, 1.00001, .3], [.41, .99, .3]]))
        self.assertGreaterEqual(faces[0], 0)
        self.assertEqual(at[0], 0.)
        self.assertEqual(faces[1], -1)

    def test_small_outward_steps_do_not_accumulate_past_wall(self):
        boundary = Boundaries({"walls": self.data.patch_surface("walls")}, {"walls"}, set())
        eps = boundary.hit_tolerance
        start = np.array([[.4, 1.+.4*eps, .3]])
        faces, at = boundary.first_faces(start, start + [.001, .3*eps, 0.])
        self.assertGreaterEqual(faces[0], 0)
        self.assertEqual(at[0], 0.)

    def test_grazing_contact_crosses_onto_neighbouring_wall_triangle(self):
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for point in [(-1, 0, 0), (0, -1, 0), (0, 1, 0), (1, 0, -1.e-6)]:
            points.InsertNextPoint(point)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3, [0, 1, 2])
        cells.InsertNextCell(3, [1, 3, 2])
        surface = vtk.vtkPolyData()
        surface.SetPoints(points)
        surface.SetPolys(cells)
        boundary = Boundaries({"wall": surface}, {"wall"}, set())
        events = []
        end, speed, live = boundary.after_rebound(
            0, np.array([-.125, 0., 1.e-16]), np.array([1., 0., 0.]), None, None, .25,
            lambda patch, left, point: events.append(left))
        self.assertTrue(live)
        self.assertEqual(len(events), 1)
        self.assertAlmostEqual(events[0], .125, places=7)
        self.assertLess(end[2], -1.e-6 * end[0])
        self.assertAlmostEqual(np.linalg.norm(speed), 1.)

        # A sub-tolerance crossing just before the edge can leave the
        # endpoint well outside the next face, without intersecting it.
        tol = boundary.hit_tolerance
        start = np.array([[-.01, 0., -.1*tol]])
        finish = np.array([[.01, 0., .2*tol]])
        faces, at = boundary.first_faces(start, finish)
        self.assertEqual(faces[0], 0)
        self.assertAlmostEqual(at[0], 1/3)
        # The same tiny displacement on a single plane is roundoff.
        faces, _ = boundary.first_faces(start, finish - [.025, 0., 0.])
        self.assertEqual(faces[0], -1)

    def test_sliding_across_a_crease_from_roundoff_distance(self):
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for point in [(-1, 0, 0), (0, -1, 0), (0, 1, 0), (1, 0, -.1)]:
            points.InsertNextPoint(point)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3, [0, 1, 2])
        cells.InsertNextCell(3, [1, 3, 2])
        surface = vtk.vtkPolyData()
        surface.SetPoints(points)
        surface.SetPolys(cells)
        boundary = Boundaries({"wall": surface}, {"wall"}, set(), restitution=0.)
        tol = boundary.hit_tolerance
        # First segment starts a few ulps outside. The other crosses the
        # first triangle by less than the tolerance before reaching the edge.
        start = np.array([[-.01, 0., .1*tol], [-.01, 0., -.1*tol]])
        finish = np.array([[.01, 0., .1*tol], [.01, 0., .2*tol]])
        faces, at = boundary.first_faces(start, finish)
        np.testing.assert_array_equal(faces, [1, 0])
        np.testing.assert_allclose(at, [.5, 1/3])

    def test_tangential_motion_on_inclined_wall_does_not_rehit_at_zero_time(self):
        surface = self.data.patch_surface("walls")
        xyz = vtk_to_numpy(surface.GetPoints().GetData())
        xyz[:, 1] += .13*xyz[:, 0]
        boundary = Boundaries({"walls": surface}, {"walls"}, set())
        faces, _ = boundary.first_faces(np.array([[.4, .99, .3]]), np.array([[.4, 1.2, .3]]))
        pos = np.array([.4, 1.052, .3])
        events = []
        end, speed, live = boundary.after_rebound(
            faces[0], pos, np.array([.1, .013, 0.]), np.array([0., 1., 0.]), .1, .005,
            lambda *event: events.append(event))
        self.assertTrue(live)
        self.assertEqual(events, [])
        self.assertGreater(end[0], pos[0])
        self.assertAlmostEqual(end[1], 1 + .13*end[0])
        self.assertAlmostEqual(speed[1], .13*speed[0])

    def test_cyclone_grazing_step_at_1306_ms(self):
        # Particle 16 at 1.306 s. The rounded chord has a tiny outward
        # component even though both the velocity and the target point inward.
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        points.InsertNextPoint(-.49190911650657654, -.08441232889890671, .5333333015441895)
        points.InsertNextPoint(-.49190911650657654, -.08441232889890671, .5666666626930237)
        points.InsertNextPoint(-.4967951476573944, -.05093556270003319, .5333333015441895)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3, [0, 1, 2])
        surface = vtk.vtkPolyData()
        surface.SetPoints(points)
        surface.SetPolys(cells)
        boundary = Boundaries({"wall": surface}, {"wall"}, set())
        pos = np.array([-.4954849755900712, -.05991223980753198, .5403513293132225])
        speed = np.array([8.455140043969927e-15, -3.0306686276261073e-14, -.011904569012992172])
        target = np.array([-1.5089847287582283e-17, 8.4828877947772325e-16, -.011904569012998887])
        events = []
        end, _, live = boundary.after_rebound(
            0, pos, speed, target, .0012149764925531719, .0009999999999998899,
            lambda *event: events.append(event))
        self.assertTrue(live)
        self.assertEqual(events, [])
        self.assertAlmostEqual(end[2], .5403394247442095, places=14)
        # The same face still detects a resolvable outward displacement.
        faces, at = boundary.first_faces(pos[None], (pos - [1.e-7, 0., 0.])[None])
        self.assertEqual(faces[0], 0)
        self.assertAlmostEqual(at[0], 0.)

    def test_cyclone_damped_sliding_at_cone_edge(self):
        # Adjacent triangles 1025/1027 at 5.471 s. The load presses the
        # particle against both faces and it should move along their edge.
        points = vtk.vtkPoints()
        points.SetDataTypeToDouble()
        for point in [[.3454086482524872, -.0491887927055359, -.4308662712574005],
                      [.3478236198425293, -.0166930928826332, -.4317887425422668],
                      [.3574133813381195, -.0169137287884951, -.4043497443199158],
                      [.3478235602378845, .0166931040585041, -.4317887425422668]]:
            points.InsertNextPoint(point)
        cells = vtk.vtkCellArray()
        cells.InsertNextCell(3, [0, 1, 2])
        cells.InsertNextCell(3, [1, 3, 2])
        mesh = vtk.vtkPolyData()
        mesh.SetPoints(points)
        mesh.SetPolys(cells)
        b = Boundaries({"walls": mesh}, {"walls"}, set(), restitution=.97, tangential_damping=.09)
        pos = np.array([.34801637559042914, -.016697533662304163, -.43123721283166216])
        v = np.array([-.015732241401860563, .0003502412536731232, -.04501153721121958])
        target = np.array([-2.5291549995802576e-13, -7.877732320638042e-12, -1.0301060420198038])
        end, speed, live = b.after_rebound(0, pos, v, target, .10513229202379865, .001,
                                            lambda *event: None)
        self.assertTrue(live)
        self.assertLess(end[2], pos[2])
        normals = b.normals/np.linalg.norm(b.normals, axis=1)[:, None]
        np.testing.assert_allclose(normals @ speed, 0., atol=1e-12)
        self.assertTrue(((normals*(end-b.face_origins)).sum(axis=1) < 1e-12).all())

    def test_too_many_distinct_rebounds_fail_instead_of_hanging(self):
        boundary = Boundaries({"walls": self.data.patch_surface("walls")}, {"walls"}, set())
        faces, _ = boundary.first_faces(np.array([[.4, .9, .3]]), np.array([[.4, 1.1, .3]]))
        # Distinct positive flight times never trigger the zero-progress guard.
        boundary.diameter = 5e-6
        with self.assertRaisesRegex(ValueError, "1024.*粒径 5 µm.*パッチ walls"):
            boundary.after_rebound(faces[0], np.array([.4, 1., .3]), np.array([0., 1., 0.]),
                                   None, None, 1025., lambda *event: None)

    def test_wall_directed_drag_returns_after_a_positive_flight_time(self):
        boundary = Boundaries({"walls": self.data.patch_surface("walls")}, {"walls"}, set())
        pos = np.array([.4, 1., .3])
        faces, _ = boundary.first_faces(np.array([[.4, .9, .3]]), np.array([[.4, 1.1, .3]]))
        times = []
        end, _, live = boundary.after_rebound(
            faces[0], pos, np.array([0., .1, 0.]), np.array([0., 1., 0.]), .1, .05,
            lambda patch, remaining, point: times.append(.05-remaining))
        self.assertTrue(live)
        self.assertGreater(len(times), 0)
        self.assertTrue(np.all(np.diff([0., *times]) > 0))
        self.assertLessEqual(end[1], 1.)
