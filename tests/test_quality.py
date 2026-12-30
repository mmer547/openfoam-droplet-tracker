import json
import sqlite3
import tempfile
import unittest
import zlib
from contextlib import closing
from pathlib import Path, PureWindowsPath

from droplet_tracker import api, contracts, quality
from droplet_tracker.droplet_results import calculate, read_result, result_uri
from test_droplet_results import make_case, config


class Inventory(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.marker = make_case(self.folder/"case")
        self.path = self.folder/"result.drops"

    def test_sqlite_device_paths(self):
        for path in (r"\\?\C:\case #100%\a.drops", r"C:\case #100%\a.drops"):
            self.assertEqual(result_uri(PureWindowsPath(path)), "file:///C:/case%20%23100%25/a.drops?mode=ro")
        for path in (r"\\?\UNC\server\share\a.drops", r"\\server\share\a.drops"):
            self.assertEqual(result_uri(PureWindowsPath(path)), "file:////server/share/a.drops?mode=ro")
        if self.path.drive:
            calculate(config(self.marker), self.path)
            extended = Path("\\\\?\\"+str(self.path.absolute()).removeprefix("\\\\?\\"))
            self.assertEqual(quality.audit(extended), quality.audit(self.path))

    def test_rounding_events_and_outlets(self):
        p = contracts.read("examples/box.json")["parameters"]
        calculate(contracts.to_form(contracts.normalize(p, "run", self.folder)), self.path)
        (self.folder/"case").rename(self.folder/"offline")
        q = quality.audit(self.path)
        self.assertEqual(q["frames"], 5)
        self.assertEqual([g["final"]["active"]["tracked"] for g in q["groups"]], [15, 7, 0, 0, 0])
        self.assertEqual([v["tracked"] for v in q["totals"].values()], [63, 22, 3, 0, 0, 12, 26, 0])
        self.assertAlmostEqual(q["totals"]["injected"]["drops"], 707.5141402540684)
        self.assertAlmostEqual(q["totals"]["injected"]["kg"], 1.35748822360553e-5, places=17)
        self.assertAlmostEqual(q["groups"][4]["rounding_delta_kg"], 5.66370614359173e-7, places=17)
        self.assertEqual(q["groups"][4]["wall_deposits"]["walls"]["tracked"], 3)
        self.assertEqual(quality.metrics(q)["outlet_0_tracked"]["value"], 12)
        rates = api.flow_rates(self.path, .3)
        self.assertEqual(len(rates["edges_s"]), 6)
        self.assertAlmostEqual(rates["edges_s"][-1]-rates["edges_s"][-2], .05)
        self.assertAlmostEqual(rates["groups"][2]["streams"]["injected"]["kg_per_s"][0],
                               5/8*2.5e-7/.3, places=17)
        with self.assertRaises(ValueError):
            api.flow_rates(self.path, 0)

    def test_offline_reject_inconsistent_record(self):
        calculate(config(self.marker), self.path)
        s = json.loads(read_result(self.path, "summary"))
        self.assertEqual(quality.audit(self.path)["outside"], 0)
        for change, code in [("weight", "weight"), ("count", "balance"), ("patch", "events")]:
            data = json.loads(json.dumps(s))
            group = data["groups"][0]
            if change == "weight":
                group["weight"] *= 2
            elif change == "count":
                group["inventory"][0][0] += 1
            else:
                group["inventory"][-1][5] -= 1
                group["inventory"][-1][6] += 1
            with closing(sqlite3.connect(self.path)) as db:
                db.execute("UPDATE metadata SET value=? WHERE key='summary'",
                           (zlib.compress(json.dumps(data).encode()),))
                db.commit()
            with self.assertRaises(quality.Violation) as caught:
                quality.audit(self.path)
            self.assertEqual(caught.exception.code, "quality."+code)

    def test_zero_group_and_early_stop(self):
        c = dict(config(self.marker), rows=[dict(diameter=100, percent=99), dict(diameter=2000, percent=1)],
                 mode="mass", amount=.00001, track_all=True, end=2.)
        calculate(c, self.path)
        q = quality.audit(self.path)
        self.assertEqual(q["groups"][1]["final"]["injected"]["tracked"], 0)
        self.assertEqual(q["totals"]["active"]["tracked"], 0)

    def test_legacy_without_inlet_column_and_unknown_frames(self):
        calculate(config(self.marker), self.path)
        summary = api.read_result(self.path)
        self.assertEqual(summary["version"], 2)
        summary.pop("version")
        summary.pop("inlet_interaction")
        for g in summary["groups"]:
            for row in g["inventory"]:
                self.assertEqual(row.pop(), 0)
        with closing(sqlite3.connect(self.path)) as db:
            db.execute("UPDATE metadata SET value=? WHERE key='summary'",
                       (zlib.compress(json.dumps(summary).encode()),))
            db.commit()
            self.assertNotIn("inlet_escape", quality.audit(self.path)["totals"])
            self.assertNotIn(b"inlet_escape", api.read_result(self.path, "inventory"))
            db.execute("INSERT INTO points VALUES(0, 999, ?)", (b"",))
            db.commit()
        with self.assertRaises(quality.Violation):
            quality.audit(self.path)
