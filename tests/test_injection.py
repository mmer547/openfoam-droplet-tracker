import tempfile
import unittest
from pathlib import Path

import numpy as np

from droplet_app import Jobs
from droplet_tracker.droplet_results import calculate
from droplet_tracker.injection import sample_source, validate_source
from test_droplet_results import config, make_case, points


class SourceTests(unittest.TestCase):
    def test_all_shapes_repeatable_and_uniform(self):
        center = np.array([3., 2., 1.])
        for shape in ("point", "line", "box", "ring", "disk", "sphere", "shell", "rectangle"):
            with self.subTest(shape=shape):
                source = dict(shape=shape, center=center.tolist(), end=[5, 6, 7], normal=[0, 0, 2],
                              radius=2., width=2., height=4., angle=90)
                xyz = sample_source(source, 20000, 42)
                np.testing.assert_array_equal(xyz[:5], sample_source(source, 5, 42))
                delta = xyz-center
                if shape in ("line", "box"):
                    f = delta/[2, 4, 6]
                    self.assertTrue(np.all((f >= 0) & (f <= 1)))
                    np.testing.assert_allclose(f.mean(axis=0), .5, atol=.01)
                    if shape == "line":
                        np.testing.assert_allclose(f[:, 0], f[:, 2])
                    else:
                        self.assertGreater(np.std(f[:, 0]-f[:, 2]), .35)
                    continue
                np.testing.assert_allclose(delta.mean(axis=0), 0, atol=.04)
                if shape == "point":
                    self.assertFalse(delta.any())
                if shape == "rectangle":
                    np.testing.assert_allclose(abs(delta).max(axis=0), [2, 1, 0], atol=.01)
                if shape in ("ring", "disk", "sphere", "shell"):
                    r = np.linalg.norm(delta, axis=1)/2
                    self.assertTrue(np.all(r <= 1+1e-12))
                    if shape in ("ring", "disk"):
                        self.assertFalse(delta[:, 2].any())
                    if shape in ("ring", "shell"):
                        np.testing.assert_allclose(r, 1)
                    else:
                        # A uniform disk has E[r²] = 1/2 and a solid sphere E[r²] = 3/5.
                        self.assertAlmostEqual((r*r).mean(), .5 if shape == "disk" else .6, delta=.01)

    def test_invalid_geometry(self):
        for source in (dict(shape="box", end=[1, 0, 1]), dict(shape="line", end=[0, 0, 0]),
                       dict(shape="shell", radius=-1), dict(shape="disk", normal=[0]*3, radius=1),
                       dict(shape="sphere", radius=float("inf")), dict(shape="invalid")):
            with self.assertRaises(ValueError):
                validate_source(dict(source, center=[0, 0, 0]))


class PlacementTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.jobs = Jobs(Path(tmp.name))
        self.marker = make_case(Path(tmp.name)/"case")
        self.config = config(self.marker)

    def test_geometry_and_slice_time(self):
        case = self.marker.parent
        (case/"1").mkdir()
        (case/"1/U").write_text((case/"0/U").read_text().replace("(1 0 0)", "(-1 0 0)"))
        placement = self.jobs.placement_data("/placement", self.config)
        self.assertEqual(placement["bounds"], [0, 1, 0, 1, 0, 1])
        self.assertEqual({p["name"] for p in placement["geometry"]}, {"inlet", "walls", "outletA", "outletB"})
        for axis, start in enumerate([0., .25, .5]):
            data = dict(self.config, axis=axis, position=.5, start=start)
            image = self.jobs.placement_data("/slice", data)
            self.assertEqual(image["time"], start)
            self.assertEqual(len(image["values"]), image["width"]*image["height"])
            np.testing.assert_allclose(image["values"], 1-2*start)
        with self.assertRaises(ValueError):
            self.jobs.placement_data("/slice", dict(data, position=-1))

    def test_geometry_does_not_require_velocity_or_cell_point_export(self):
        for engine in ("vtk", "cell"):
            info = self.jobs.placement_data("/placement", dict(self.config, engine=engine))
            self.assertEqual(info["bounds"], [0, 1, 0, 1, 0, 1])
            flow = self.jobs.placement.flow
            self.assertIsNone(flow.sampler)
            self.assertFalse(flow.cache)
            for mesh in self.jobs.placement.patches.values():
                self.assertIsNone(mesh.GetPointData().GetArray("U"))
                self.assertIsNone(mesh.GetCellData().GetArray("U"))

    def test_zero_count_diameter_keeps_group_order(self):
        source = dict(shape="point", mode="mass", track_all=True, center=[.5]*3, amount=.001,
                      rows=[dict(diameter=2000, percent=50), dict(diameter=100, percent=50)])
        data = dict(self.config, sources=[source], rho=1000.)
        empty, full = self.jobs.placement_data("/preview", data)["groups"]
        self.assertEqual((empty["count"], empty["points"]), (0, []))
        self.assertEqual(full["count"], 955)

    def test_velocity_pixels_match_tracker_coordinates(self):
        field = self.marker.parent/"0/U"
        field.write_text(field.read_text().replace(
            "internalField uniform (1 0 0);", "internalField nonuniform List<vector> 2 ((1 0 0) (3 0 0));"))
        for axis in range(3):
            image = self.jobs.placement_data("/slice", dict(self.config, axis=axis, position=.4))
            w, h = image["width"], image["height"]
            xyz, values = [], []
            for x, y in [(0, 0), (w-1, 0), (0, h-1), (w//3, h//2)]:
                p = [(x+.5)/w, (y+.5)/h]
                p.insert(axis, .4)
                xyz.append(p)
                values.append(image["values"][y*w+x])
            velocity, valid = self.jobs.placement.flow.sample(0, np.array(xyz))
            self.assertTrue(valid.all())
            np.testing.assert_allclose(values, np.linalg.norm(velocity, axis=1), rtol=1e-6)

    def test_sources_and_diameter_specific_wall_overlap(self):
        source = dict(shape="point", mode="count", rows=self.config["rows"])
        data = dict(self.config, rho=None, inlet=None, outlets=[], sources=[
            dict(source, center=[.25, .25, .25]),
            dict(source, center=[.25, 2.e-5, .25]),
            dict(source, center=[-.01, .25, .25])])
        groups = self.jobs.placement_data("/preview", data)["groups"]
        self.assertEqual([g["source"] for g in groups], [0, 0, 1, 1, 2, 2])
        self.assertEqual([g["outside"] for g in groups], [0, 0, 0, 0, 32, 16])
        self.assertEqual([g["overlap"] for g in groups], [0, 0, 0, 16, 0, 0])
        self.assertEqual([g["points"][3] for g in groups], [0, 0, 0, 2, 1, 1])

    def test_preview_seed_reproduces_internal_releases(self):
        source = dict(shape="disk", center=[.2, .5, .5], normal=[1, 0, 0], radius=.2,
                      mode="count", rows=self.config["rows"])
        c = dict(self.config, sources=[source], seed=None, duration=0., interval=.05)
        preview = self.jobs.placement_data("/preview", c)
        self.assertIs(type(preview["seed"]), int)
        fixed = dict(c, seed=preview["seed"])
        self.assertEqual(preview, self.jobs.placement_data("/preview", fixed))
        result = self.jobs.folder/"preview.drops"
        saved = calculate(fixed, result)
        self.assertEqual(saved["seed"], preview["seed"])
        for i, group in enumerate(preview["groups"]):
            xyz = np.asarray(group["points"]).reshape(-1, 4)[:, :3]
            np.testing.assert_allclose(points(result, 0, i)[:, :3], xyz+[.05, 0, 0])

    def test_inlet_and_large_preview(self):
        inlet = self.jobs.placement_data("/preview", self.config)["groups"]
        self.assertEqual([g["checked"] for g in inlet], [32, 16])
        self.assertFalse(any(inlet[0]["points"][::4]))
        source = dict(shape="point", mode="count", center=[.5]*3,
                      rows=[dict(count=200000, diameter=10)])
        group, = self.jobs.placement_data("/preview", dict(self.config, sources=[source]))["groups"]
        self.assertEqual((group["count"], group["checked"], len(group["points"])), (200000, 100000, 8000))
