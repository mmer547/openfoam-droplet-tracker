import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from droplet_tracker.droplet_results import calculate, injection_groups, prepare, read_result
from droplet_tracker.injection import sample_source
from test_droplet_results import config, make_case, points
from test_parcel_tracking import two_boxes
from track_particles import CellPointFlow


def point(y, count=3):
    return dict(name="点", shape="point", center=[.2, y, .5], velocity=None,
                mode="count", rows=[dict(diameter=2000, count=count)])


class MultiSourceTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.result = self.folder/"run.drops"
        self.config = dict(config(make_case(self.folder/"case")), duration=0., interval=.05,
                           sources=[point(.25), point(.75, 5)])

    def test_separate_velocities_and_source_inventories_offline(self):
        self.config["sources"][1]["velocity"] = [1., 0., -10.]
        self.config["inlet"] = ""
        calculate(self.config, self.result)
        (self.folder/"case").rename(self.folder/"offline")
        saved = json.loads(read_result(self.result, "summary"))
        self.assertEqual(saved["sources"], self.config["sources"])
        self.assertEqual([g["source"] for g in saved["groups"]], [0, 1])
        a, b = saved["groups"]
        # Both sources have the same diameter. Only the second hits the floor.
        self.assertEqual(a["inventory"][-1], [3, 0, 0, 0, 0, 3, 0, 0])
        self.assertEqual(b["inventory"][-1], [5, 0, 5, 0, 0, 0, 0, 0])
        np.testing.assert_allclose(points(self.result, 0, 0)[:, 2], .5)
        np.testing.assert_allclose(points(self.result, len(saved["times"])-1, 1)[:, 2], .001)
        rows = list(csv.DictReader(read_result(self.result, "particles").decode("utf-8-sig").splitlines()))
        self.assertEqual([r["source"] for r in rows], ["0"]*3 + ["1"]*5)
        self.assertEqual(len({(r["source"], r["id"]) for r in rows}), 8)

    def test_independent_mass_rate_and_all_drops(self):
        sources = [dict(point(.25), mode="mass", amount=2., rows=[
            dict(diameter=100, count=3, percent=25), dict(diameter=200, count=2, percent=75)]),
            dict(point(.75), mode="rate", amount=.002, track_all=True,
                 rows=[dict(diameter=200, percent=100)])]
        c = dict(self.config, sources=sources, rho=1000., duration=.5)
        plan = injection_groups(dict(sources=sources, duration=.5, rho=1000.))
        saved = calculate(c, self.result)
        self.assertEqual([g["source"] for g in plan], [0, 0, 1])
        self.assertEqual([g["count"] for g in plan], [3, 2, 239])
        self.assertEqual(saved["sources"][1]["rows"][0]["count"], 239)
        self.assertNotIn("count", sources[1]["rows"][0])
        for group, kg in zip(saved["groups"], [.0005, .0015, .000001]):
            final = group["inventory"][-1]
            self.assertEqual(group["count"], sum(final[1:]))
            self.assertLess(abs(group["count"]*group["mass_kg"]-kg), group["mass_kg"]/2)
        self.assertEqual(saved["groups"][2]["weight"], 1.)

    def test_seed_order_and_mixed_inlet(self):
        disk = dict(point(.75, 12), shape="disk", radius=.15, normal=[1., 0., 0.])
        c = dict(self.config, sources=[dict(point(.25), shape="inlet"), disk])
        s = calculate(c, self.result)
        np.testing.assert_allclose(points(self.result, 0, 0)[:, 0], .05)
        initial = sample_source(disk, 12, c["seed"]+1)
        np.testing.assert_allclose(points(self.result, 0, 1)[:, :3], initial + [.05, 0., 0.])
        self.assertEqual(s["groups"][1]["inventory"][-1][6], 12)

    def test_reject_bad_second_source_before_integrating_first(self):
        for y, error in ((1.2, "領域外 3"), (.0002, "壁面と重なる点 3")):
            c = dict(self.config, sources=[point(.25), point(y)])
            with patch("track_particles.run") as track:
                with self.assertRaisesRegex(ValueError, f"投入領域 2.*{error}"):
                    calculate(c, self.result)
                track.assert_not_called()
                self.assertFalse(self.result.exists())

    def test_internal_releases_keep_inlet_escape_separate(self):
        origin = dict(point(.25), center=[.01, .25, .5], velocity=[-2., 0., 0.])
        c = dict(self.config, sources=[origin], end=.02, dt=.01)
        s = calculate(c, self.result)
        self.assertEqual(s["groups"][0]["inventory"][-1], [3, 0, 0, 0, 0, 0, 0, 3])

    def test_invalid_input(self):
        for sources in ([], [dict(point(.25), velocity=[1., 0.])], [dict(point(.25), shape="inlet")],
                        [dict(point(.25), mode="rate", amount=1.)], [point(.25, 0)]):
            with self.subTest(sources=sources), self.assertRaises(ValueError):
                prepare(dict(self.config, sources=sources, inlet=None))

    def test_internal_release_with_exported_cell_data(self):
        data = two_boxes(self.folder)
        flow = CellPointFlow.__new__(CellPointFlow)
        flow.sampler, flow.times = data, np.array([0.])
        flow.boundary_surfaces = lambda: {name: data.patch_surface(name)
                                          for name in ("inlet", "outlet", "walls")}
        for engine in ("cell", "parcel"):
            path = self.folder/(engine+".drops")
            with patch("track_particles.CellPointFlow", return_value=flow):
                saved = calculate(dict(self.config, engine=engine, outlets=["outlet"]), path)
            self.assertEqual([g["inventory"][-1][5] for g in saved["groups"]], [3, 5])
