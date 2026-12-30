import unittest
from pathlib import Path

from droplet_tracker import contracts as io
from droplet_tracker.droplet_results import prepare
from test_droplet_results import config


class Contracts(unittest.TestCase):
    def setUp(self):
        self.base = io.read("examples/box.json")
        self.p = self.base["parameters"]

    def test_units_and_roundtrip(self):
        io.validate_shape(self.base, io.schema("request"))
        resolved = io.normalize(self.p, "run", ".")
        self.assertEqual(resolved["sources"][0]["sizes"][1]["diameter"], {"value": .0001, "unit": "m"})
        self.assertEqual(resolved["sources"][1]["mass_rate"]["value"], 2e-6)
        self.assertEqual(resolved["sources"][2]["mass"]["value"], 1.2e-5)
        form = io.to_form(resolved)
        self.assertEqual([g["count"] for g in prepare(form)], [32, 16, 8, 4, 3])
        self.assertEqual(io.normalize(io.from_form(form), "validate", "."), resolved)
        self.assertNotIn("velocity_m_s", resolved["sources"][0])
        self.assertNotIn("count", resolved["sources"][2]["sizes"][0])

    def test_single_inlet_parcel(self):
        c = dict(config(Path("box.foam")), engine="parcel", velocity=[0, 0, 0], seed=None)
        p = io.normalize(io.from_form(c), "run", ".", generate=False)
        self.assertNotIn("contact_path", p["tracking"])
        self.assertNotIn("sampling", p)
        self.assertIsNone(p["seed"])
        self.assertEqual(io.to_form(p)["velocity"], [0, 0, 0])
        self.assertNotIn("sources", io.to_form(p))

    def test_strict_json(self):
        for raw in ('{"x":1,"x":2}', 'NaN', 'Infinity', '1e999'):
            with self.assertRaises(ValueError):
                io.loads(raw)
        for key in ("dt", "rho"):
            with self.assertRaises(ValueError):
                prepare(dict(config(Path("box.foam")), **{key: True}))

    def test_reject_invalid(self):
        a, b, c = self.p["sources"]
        for obj, key, value in [(a, "id", "C"), (a["sizes"][0]["diameter"], "unit", "mm"),
                                (a, "track_all", True), (b, "velocity_m_s", [0, 0]),
                                (self.p["time"], "dt_s", True), (c["sizes"][0], "count", 2),
                                (self.p["tracking"], "engine", "parcel"),
                                (b["sizes"][0], "mass_percent", 55), (b, "radius_m", -1)]:
            original = obj.copy()
            obj[key] = value
            with self.subTest(key=key), self.assertRaises(io.Invalid):
                io.normalize(self.p, "run", ".")
            obj.clear()
            obj.update(original)
