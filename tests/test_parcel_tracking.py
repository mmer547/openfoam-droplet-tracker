import csv
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from cell_point import CellPointData
from parcel_tracking import ParcelTracker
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
