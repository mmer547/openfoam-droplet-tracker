"""Check ID pairing and balances using tiny synthetic inputs, without the Wilson case."""
import io
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np

from compare_wilson import compare, injection, inventory, read_tracks, step_index


class WilsonComparisonTests(unittest.TestCase):
    def test_original_seed_ids_survive_exclusion(self):
        with tempfile.TemporaryDirectory() as folder:
            case = Path(folder)
            (case/"tracks").mkdir()
            xyz = np.zeros((2048, 3))
            xyz[1142, 0] = .00515
            xyz[1143, 1] = .001
            np.savetxt(case/"tracks/seeds-2048.csv", xyz, delimiter=",", header="x,y,z")
            for st in (11, 26):
                seeds, ids, d = injection(case, st)
                self.assertEqual(len(ids), 2047)
                self.assertEqual(ids[1142], 1143)
                self.assertEqual(seeds[1142, 1], .001)
                self.assertAlmostEqual((d/.0103)**2*770*10000/9, st/100)

    def setUp(self):
        self.seeds = np.array([[0., 0., .279], [.001, 0., .279], [-.001, 0., .279]])
        self.releases = ("id,time,x,y,z,status,patch\n"
                         "0,0,0,0,.279,active,\n1,0,.001,0,.279,active,\n2,0,-.001,0,.279,active,\n")
        self.hits = ("2,.024,.0381,0,-.039,escaped,section\n"
                     "0,.021,.02,.001,-.03,deposited,bend\n"
                     "1,.022,.02,.002,-.03,deposited,bend\n")

    def read(self, hits):
        return read_tracks(io.StringIO(self.releases+hits), self.seeds)

    def test_changed_ids_and_contact_differences(self):
        first = self.read(self.hits)
        second = self.read("0,.020959,.02,.001003,-.03,deposited,bend\n"
                           "1,.024,.0381,0,-.039,escaped,section\n"
                           "2,.020,.03,0,-.031,deposited,bend\n")
        result = compare(first, second, 40)
        self.assertEqual((result["lost"], result["gained"], result["common"]), (1, 1, 1))
        self.assertEqual((result["earlier_step"], result["later_step"]), (2, 1))
        self.assertAlmostEqual(result["dt_us"][0], 41.)
        self.assertAlmostEqual(result["signed_dt_us"], -41.)
        self.assertAlmostEqual(result["dx_um"][0], 3.)

    def test_step_at_endpoint_ignores_roundoff(self):
        times = np.array([.02 - 1e-13, .02, .02 + 1e-13, .02 + 1e-10])
        np.testing.assert_array_equal(step_index(times, 40), [500, 500, 500, 501])

    def test_upstream_removal_and_unresolved_bounds(self):
        tracks = self.read("1,.3,0,0,-.02,active,\n"
                           "0,.021,.02,.001,-.03,deposited,bend\n"
                           "2,.01,0,0,.01,deposited,upstream\n")
        result = inventory(tracks, 5e-6)
        self.assertEqual((result["lo_pct"], result["hi_pct"]), (50., 100.))
        self.assertAlmostEqual(result["mass_kg"]/(3*908.6*math.pi*(5e-6)**3/6), 1.)

    def test_reject_incomplete_or_misidentified_records(self):
        for hits in (self.hits.replace("2,.024", "1,.024"),
                     self.hits.replace(".0381", ".035"),
                     self.hits.replace("deposited,bend", "outside,"), ""):
            with self.assertRaises(ValueError):
                self.read(hits)
        self.seeds[1, 0] += .0001
        with self.assertRaises(ValueError):
            self.read(self.hits)
