import unittest
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from track_particles import Boundaries, CellSampler, DEFAULT_CELL_CACHE_SIZE, Flow, triangles


def flow_for(*fields, cell_cache_size=DEFAULT_CELL_CACHE_SIZE):
    flow = Flow.__new__(Flow)
    flow.times = np.arange(len(fields), dtype=float)
    flow.field = Mock(side_effect=fields.__getitem__)
    flow.sampler = None
    flow.cell_cache_size = cell_cache_size
    return flow


def boxes():
    image = vtk.vtkImageData()
    image.SetDimensions(3, 2, 2)
    convert = vtk.vtkAppendFilter()
    convert.AddInputData(image)
    convert.Update()
    grid = convert.GetOutput()
    values = numpy_to_vtk(vtk_to_numpy(grid.GetPoints().GetData()).copy())
    values.SetName("U")
    grid.GetPointData().SetVectors(values)
    return grid


class SamplingTests(unittest.TestCase):
    def test_false_inside_retries_only_a_containing_neighbor(self):
        sampler = CellSampler(boxes())
        # Simulate a negative signed distance on the wrong side of a warped
        # face. The false candidate has no tetrahedron containing the point.
        sampler.locate = Mock(return_value=0)
        points = np.array([[1.1, .4, .6]])
        ok, rows, ids, weights = sampler.stencil(points)
        self.assertTrue(ok.all())
        self.assertTrue((weights >= 0.).all())
        coords = vtk_to_numpy(sampler.grid.GetPoints().GetData())
        np.testing.assert_allclose(weights @ coords[ids], points[0])
        with self.assertRaisesRegex(ValueError, "補間"):
            sampler.stencil(np.array([[2.1, .4, .6]]))

    def test_cut_cell_uses_patch_diagonal_for_missed_wall_point(self):
        # A warped pentagon spans a different volume with a different diagonal.
        xyz = np.array([
            [.01840453, -.00635799, .0264], [.01841015, -.00631603, .02638692],
            [.01840425, -.00597709, .02684603], [.01839945, -.00600481, .02689854],
            [.01880038, -.00638927, .0264], [.01880646, -.00634775, .02638479],
            [.01878064, -.00627184, .02670444], [.01886134, -.00598914, .02684792],
            [.0188, -.006, .0269], [.01880313, -.00631808, .02674004]])
        points = vtk.vtkPoints()
        points.SetData(numpy_to_vtk(xyz))
        faces = vtk.vtkCellArray()
        for ring in ([0, 3, 2, 1], [4, 0, 1, 5], [2, 7, 6, 5, 1], [8, 7, 2, 3],
                     [4, 5, 6, 9], [9, 6, 7, 8], [3, 0, 4, 9, 8]):
            faces.InsertNextCell(len(ring), ring)
        grid = vtk.vtkUnstructuredGrid()
        grid.SetPoints(points)
        grid.InsertNextCell(vtk.VTK_POLYHEDRON, len(xyz), list(range(len(xyz))), faces)
        sampler = CellSampler(grid)
        query = np.array([[.01847893, -.00613248, .0267295], [.01847893, -.00638, .0267295]])
        ok, rows, ids, weights = sampler.stencil(query)
        np.testing.assert_array_equal(ok, [True, False])
        self.assertTrue((weights >= 0.).all())
        np.testing.assert_allclose(weights @ xyz[ids], query[0], atol=1e-12, rtol=0)

    def test_cyclone_warped_face_does_not_amplify_gas_velocity(self):
        # Cell 8306 at 1.731 s. The only nonzero velocity is at vertex 1.
        # VTK gave it weight -12.55 at this interior point.
        vertices = np.array([
            [.399283826, .229333565, -.111659445],
            [.389180601, .220126003, -.069092102],
            [.423319787, .217412561, -.067024134],
            [.411164671, .216607153, -.099491671],
            [.390227824, .250598907, -.100928776],
            [.394346148, .260181338, -.076275080],
            [.407145649, .247599125, -.064637586],
        ], dtype=np.float32)
        points = vtk.vtkPoints()
        points.SetData(numpy_to_vtk(vertices))
        faces = vtk.vtkCellArray()
        for face in ([0, 3, 2, 1], [0, 1, 5, 4], [1, 2, 6, 5], [0, 4, 5, 6, 2, 3]):
            faces.InsertNextCell(len(face), face)
        grid = vtk.vtkUnstructuredGrid()
        grid.SetPoints(points)
        grid.InsertNextCell(vtk.VTK_POLYHEDRON, 7, list(range(7)), faces)
        data = np.zeros((7, 3))
        data[1] = [-7.065856, 11.065827, -1.6023786]
        values = numpy_to_vtk(data)
        values.SetName("U")
        grid.GetPointData().SetVectors(values)
        flow = flow_for(grid)
        xyz = np.array([[.40574960519153186, .22319584591821032, -.09710970389460928]])
        velocity, valid = flow.sample(0., xyz)
        self.assertTrue(valid[0])
        _, _, nodes, weights = flow.sampler.stencil(xyz)
        self.assertTrue((weights >= 0).all())
        self.assertAlmostEqual(weights.sum(), 1.)
        np.testing.assert_allclose(weights @ vertices[nodes], xyz[0], rtol=0., atol=1e-12)
        np.testing.assert_allclose(velocity[0], weights[nodes == 1]*data[1])

    def test_cyclone_particle_142_and_warped_cells(self):
        reader = vtk.vtkUnstructuredGridReader()
        reader.SetFileName(str(Path(__file__).parent / "data/cyclone-cells.vtk"))
        reader.Update()
        flow = flow_for(reader.GetOutput())
        # IDs 1, 10 and 142 at 2.375 s, followed by a former outside endpoint.
        points = np.array([
            [0.23606594201117337, -0.2669432599968436, -0.39384903289337414],
            [-0.11450145175674284, 0.3736877654451745, -0.3095868502557231],
            [-0.10383513616240979, -0.4131101213659698, 0.41498745983130725],
            [0.24271168, 0.44973323, 0.63122562],
        ])
        velocity, valid = flow.sample(0., points)
        np.testing.assert_array_equal(valid, True)
        self.assertEqual(velocity.dtype, np.float32)
        self.assertEqual([flow.sampler.locate(p) for p in points], [0, 1, 2, 3])
        np.testing.assert_allclose(velocity[2], [7.326304, -1.851917, -2.005562], atol=1e-6)
        for order in ([3, 2, 1, 0], [2], [0, 1], [2, 3]):
            batch, mask = flow.sample(0., points[order])
            np.testing.assert_array_equal(batch, velocity[order])
            np.testing.assert_array_equal(mask, valid[order])
        grid = reader.GetOutput()
        vtk_to_numpy(grid.GetPointData().GetArray("U"))[:] = vtk_to_numpy(grid.GetPoints().GetData())
        np.testing.assert_allclose(flow.sample(0., points[-1:])[0], points[-1:], atol=3e-8)

    def test_shared_faces_edges_inward_release_and_exterior(self):
        flow = flow_for(boxes(), cell_cache_size=1)
        points = np.array([[0, .4, .6], [1e-6, .4, .6], [1, .3, .2],
                           [1, 0, 0], [1.1, .3, .2], [-1e-6, .4, .6]])
        velocity, valid = flow.sample_release(np.zeros(len(points)), points)
        np.testing.assert_array_equal(valid, [True]*5 + [False])
        np.testing.assert_allclose(velocity[valid], points[valid], atol=1e-14)
        self.assertEqual([flow.sampler.locate(p) for p in points], [0, 0, 0, 0, 1, -1])
        self.assertEqual(flow.sampler.cell.cache_info().currsize, 1)

    def test_spatial_and_temporal_interpolation_at_release(self):
        first = boxes()
        second = vtk.vtkUnstructuredGrid()
        second.DeepCopy(first)
        vtk_to_numpy(second.GetPointData().GetArray("U"))[:] += 4
        flow = flow_for(first, second)
        points = np.array([[.2, .1, .5], [1.6, .3, .7], [1, .4, .2]])
        velocity, valid = flow.sample(.25, points)
        np.testing.assert_array_equal(valid, True)
        np.testing.assert_allclose(velocity, points + 1)
        times = np.array([0., .25, 1.])
        velocity, valid = flow.sample_release(times, points)
        np.testing.assert_array_equal(valid, True)
        np.testing.assert_allclose(velocity, points + 4*times[:, None])

    def test_concave_polyhedron_rejects_gap_inside_bounds(self):
        # Extrude an L-shaped polygon. The missing corner is inside its bounding box.
        ring = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
        points = vtk.vtkPoints()
        for z in (0, 1):
            for x, y in ring:
                points.InsertNextPoint(x, y, z)
        faces = vtk.vtkCellArray()
        faces.InsertNextCell(6, list(reversed(range(6))))
        faces.InsertNextCell(6, list(range(6, 12)))
        for i in range(6):
            j = (i+1) % 6
            faces.InsertNextCell(4, [i, j, j+6, i+6])
        grid = vtk.vtkUnstructuredGrid()
        grid.SetPoints(points)
        grid.InsertNextCell(vtk.VTK_POLYHEDRON, 12, list(range(12)), faces)
        values = numpy_to_vtk(np.ones((12, 3)))
        values.SetName("U")
        grid.GetPointData().SetVectors(values)
        coords = np.array([[.5, 1.5, .5], [1.5, .5, .5], [1.5, 1.5, .5]])
        velocity, valid = flow_for(grid).sample(0., coords)
        np.testing.assert_array_equal(valid, [True, True, False])
        np.testing.assert_allclose(velocity[valid], 1.)
        surface = vtk.vtkPolyData()
        surface.SetPoints(points)
        surface.SetPolys(faces)
        boundary = Boundaries({"wall": triangles(surface)}, {"wall"}, set())
        self.assertEqual(boundary.count_enclosed(coords), 2)


if __name__ == "__main__":
    unittest.main()
