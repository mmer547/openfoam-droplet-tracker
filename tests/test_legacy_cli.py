"""Freeze the existing single-diameter interface separately from the JSON CLI."""
import csv
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import vtk

from test_droplet_results import make_case


class LegacyCLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.command = [sys.executable]
        if Path(sys.executable).stem.lower() == "pvpython":
            self.command.append("--disable-registry")
        self.command.extend(["track_particles.py", str(make_case(self.root/"case"))])

    def launch(self, name, *extra, expected=0):
        flags = ("--patch inlet --count 16 --seed 43 --injection-duration 0.5 --diameter 1e-4 "
                 "--liquid-density 1000 --gas-density 1.2 --gas-viscosity 1.81e-5 --gravity 0 0 0 "
                 "--wall-interaction stick --outlet outletA --outlet outletB --start 0 --end 1.25 "
                 "--dt 0.0625 --workers 1 --cell-cache-size 1024").split()
        result = subprocess.run(self.command+[str(self.root/name)]+flags+list(extra), capture_output=True, timeout=90)
        self.assertEqual(result.returncode, expected, result.stderr)

    def test_csv_and_flow(self):
        self.launch("tracks.csv", "--flow-csv", str(self.root/"flow.csv"), "--flow-interval", "0.3")
        self.launch("only.csv", "--flow-only", "--flow-interval", "0.3")
        self.launch("invalid.csv", "--count", "0", expected=2)
        self.assertFalse((self.root/"invalid.csv").exists())
        self.assertEqual((self.root/"tracks.csv").read_text().splitlines()[0], "id,time,x,y,z,status,patch")
        self.assertEqual((self.root/"flow.csv").read_bytes(), (self.root/"only.csv").read_bytes())
        rows = list(csv.DictReader((self.root/"flow.csv").read_text().splitlines()))
        self.assertEqual([int(v["cumulative_count"]) for v in rows if float(v["end_s"]) == 1.25], [16, 5, 4, 9])
        total = math.fsum((float(v["end_s"])-float(v["start_s"]))*float(v["mass_kg_per_s"])
                          for v in rows if v["stream"] == "outlet_total")
        self.assertAlmostEqual(total, 4.712388980384691e-9, places=20)

    def test_polydata(self):
        try:
            os.link(self.root/"case/box.foam", self.root/"link")
        except OSError as exc:
            self.skipTest(f"VTK output needs hard links: {exc}")
        for name, reader in (("tracks.vtk", vtk.vtkPolyDataReader()), ("tracks.vtp", vtk.vtkXMLPolyDataReader())):
            self.launch(name)
            reader.SetFileName(str(self.root/name))
            reader.Update()
            data = reader.GetOutput()
            self.assertEqual((data.GetNumberOfLines(), data.GetNumberOfPoints()), (16, 264))
            for field in ("particle_id", "time", "outside", "status", "patch_id"):
                self.assertIsNotNone(data.GetPointData().GetArray(field))
