"""Compare the broad phase with running the original VTK search for every curve."""
import unittest
from unittest.mock import patch

import numpy as np
import vtk

from droplet_tracker.curved_contact import _bounds, stop_at_curve
from track_particles import Boundaries, relaxation_step, triangles


def plane(origin, p1, p2):
    source = vtk.vtkPlaneSource()
    source.SetOutputPointsPrecision(vtk.vtkAlgorithm.DOUBLE_PRECISION)
    source.SetOrigin(origin)
    source.SetPoint1(p1)
    source.SetPoint2(p2)
    source.SetXResolution(4)
    source.SetYResolution(4)
    source.Update()
    return triangles(source.GetOutput())


class CurveIndexTests(unittest.TestCase):
    def compare(self, boundary, start, v, u, tau, h):
        end, _ = relaxation_step(start, v, u, tau, 0., h)
        expected = end.copy()
        with patch.object(boundary.curves, "candidates", return_value=np.arange(len(start))):
            ref = stop_at_curve(boundary, start, expected, v, u, tau, h, None)
        faces, times = stop_at_curve(boundary, start, end, v, u, tau, h, None)
        np.testing.assert_array_equal(faces, ref[0])
        np.testing.assert_array_equal(times, ref[1])
        np.testing.assert_array_equal(end, expected)
        return faces

    def test_parallel_motion_in_occupied_bins_skips_locator(self):
        wall = plane((-1, 1, -1), (-1, 1, 1), (1, -1, -1))
        b = Boundaries({"wall": wall}, {"wall"}, set())
        start = np.tile([.1, -.11, .2], (32, 1))
        v = np.tile([1., -1., 0.], (len(start), 1))
        tau, h = np.full((len(start), 1), .03), np.full((len(start), 1), .01)
        end, _ = relaxation_step(start, v, v/2, tau, 0., h)
        lo, hi = _bounds(start, end, v, v/2, tau[:, 0], h[:, 0], b.hit_tolerance)
        self.assertEqual(len(b.grid.candidates(lo, hi)), len(start))
        self.assertEqual(len(b.curves.candidates(b, lo, hi, start, v, v/2, h[:, 0])), 0)
        self.assertTrue((self.compare(b, start, v, v/2, tau, h) < 0).all())

    def test_empty_endpoint_bins_turning_points_and_long_paths(self):
        walls = {str(z): plane((-1, -1, z), (1, -1, z), (-1, 1, z)) for z in (-1, 0, 1)}
        b = Boundaries(walls, set(walls), set())
        start = np.tile([.1, .2, -.04], (27, 1))
        v = np.tile([0., 0., 1.], (len(start), 1))
        tau = np.tile([[.2], [.1], [1.]], (9, 1))
        h = tau*1.59362426004
        end, _ = relaxation_step(start, v, -v, tau, 0., h)
        self.assertEqual(len(b.grid.candidates(start, end)), 0)
        with patch.object(b.curves, "BATCH_SIZE", 8):
            faces = self.compare(b, start, v, -v, tau, h)
        np.testing.assert_array_equal(faces >= 0, [True, False, True]*9)
        with patch.object(b.curves, "MAX_PAIRS", 1):
            self.compare(b, start, v, -v, tau, h)

    def test_mixed_faces_edges_and_index_limit(self):
        cube = vtk.vtkCubeSource()
        cube.Update()
        patches = {"wall": triangles(cube.GetOutput())}
        rng = np.random.default_rng(283)
        start = rng.uniform(-.5, .5, (512, 3))
        start[:, 0] = .5 - rng.uniform(0, .012, len(start))
        v, u = rng.uniform(-2., 2., (2, *start.shape))
        tau, h = rng.uniform(.001, .025, (2, len(start), 1))
        start[:2] = [[.499, .499, .1], [.499, .499, .499]]
        v[:2], u[:2], tau[:2], h[:2] = 1., 0., .005, .003
        for limit in (1, 1_000_000):
            b = Boundaries(patches, {"wall"}, set())
            with patch.object(b.curves, "MAX_ENTRIES", limit):
                faces = self.compare(b, start, v, u, tau, h)
                self.assertTrue((faces[:2] >= 0).all())
                self.assertEqual(b.curves.offsets is None, limit == 1)

    def test_contact_within_tolerance_at_step_end(self):
        wall = plane((-1, -1, 0), (1, -1, 0), (-1, 1, 0))
        b = Boundaries({"wall": wall}, {"wall"}, set())
        v = np.tile([0., 0., 1.], (10, 1))
        h = 1e-7
        start = np.tile([.2, .3, -h-.25*b.hit_tolerance], (len(v), 1))
        faces = self.compare(b, start, v, v + [.1, 0., 0.], np.ones((len(v), 1)), h)
        self.assertTrue((faces >= 0).all())
