import csv
import gzip
import io
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from droplet_app import Handler, Jobs, catalog, load_conditions, result_path
from droplet_tracker import api, contracts, history
from test_droplet_results import make_case


class Exchange(unittest.TestCase):
    def test_large_geometry_transfer(self):
        geometry = b"[" + b"0,"*50000 + b"0]"
        for accept, compressed in (("br, gzip, deflate", True), ("gzip;q=0", False), ("", False)):
            with self.subTest(accept=accept):
                handler = Handler.__new__(Handler)
                handler.path = "/geometry"
                handler.request_version = "HTTP/1.1"
                handler.requestline = "POST /geometry HTTP/1.1"
                handler.headers = {"Accept-Encoding": accept}
                handler.wfile = io.BytesIO()
                handler.send_data(geometry)
                headers, data = handler.wfile.getvalue().split(b"\r\n\r\n", 1)
                self.assertIn(f"Content-Length: {len(data)}".encode(), headers)
                self.assertEqual(b"Content-Encoding: gzip" in headers, compressed)
                self.assertEqual(gzip.decompress(data) if compressed else data, geometry)

    def test_gui_cli_api_and_offline_replay(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            make_case(root/"case")
            jobs = Jobs(root/"runs")
            history.write(root/"box.json", contracts.read("examples/box.json"))
            config = load_conditions(root/"box.json")["config"]
            saved = jobs.export_request(config)
            validation = jobs.export_request(config, "validate")
            self.assertIn("validate", validation["command"])
            self.assertNotEqual(saved["path"], validation["path"])
            self.assertEqual(contracts.read(validation["path"])["operation"], "validate")
            self.assertEqual(load_conditions(saved["path"])["config"], config)
            self.assertIn(saved["path"].replace("'", "''"), saved["command"])
            job = jobs.start(config)
            deadline = time.monotonic()+90
            while jobs.status["state"] in ("running", "stopping", "saving"):
                if time.monotonic() > deadline:
                    jobs.stop()
                    self.fail("GUI run timed out")
                time.sleep(.05)
            self.assertEqual(jobs.status["state"], "done", jobs.status)
            command = [sys.executable]
            if Path(sys.executable).stem.lower() == "pvpython":
                command.append("--disable-registry")
            cli = subprocess.run(command+["-m", "droplet_tracker", "run", saved["path"], "--json"],
                                 capture_output=True, timeout=90)
            report = contracts.loads(cli.stdout.decode("utf-8"))
            self.assertEqual(cli.returncode, 0, report)
            run = api.run(api.load_request(root/"box.json"))
            self.assertEqual(run.exit_code, 0, run.document)
            self.assertEqual(report["metrics"], run.document["metrics"])
            (root/"case").rename(root/"removed")
            with patch("droplet_app.case_info", side_effect=AssertionError), patch(
                    "droplet_app.gas_properties", side_effect=AssertionError):
                self.assertEqual(load_conditions(run.artifact("request"))["config"], config)
                names = catalog(jobs.folder)
                self.assertIn(job["name"], names)
                self.assertEqual(len(names), 3)
                result = run.artifact("result")
                rows = list(csv.DictReader(api.read_result(result, "inventory").decode("utf-8-sig").splitlines()))
                self.assertEqual(len(rows), 25)
                self.assertEqual(sum(int(r["airborne_tracked"]) for r in rows[-5:]), 22)
                self.assertEqual(sum(int(r["outlet:outletB_tracked"]) for r in rows[-5:]), 26)
                self.assertEqual(rows[-1]["source"], "2")
                for name in names:
                    path, report = result_path(jobs.folder, name)
                    self.assertEqual(report["metrics"], run.document["metrics"])
                    self.assertEqual(contracts.read(path.parent/"resolved_input.json"),
                                     contracts.read(run.artifact("resolved_input")))
                    for section in ("summary", "inventory", "particles", "trails", "geometry"):
                        self.assertEqual(api.read_result(result, section), api.read_result(path, section))
                    for frame in range(5):
                        self.assertEqual(api.read_result(result, "points", frame), api.read_result(path, "points", frame))
                shutil.copyfile(result, jobs.folder/"legacy.drops")
                self.assertIsNone(result_path(jobs.folder, "legacy.drops")[1])
                for name in ("../legacy.drops", "../result.drops", "r01/../r01/result.drops"):
                    with self.assertRaises(ValueError):
                        result_path(jobs.folder, name)
