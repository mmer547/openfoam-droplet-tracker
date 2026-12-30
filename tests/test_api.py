import json
import sqlite3
import subprocess
import sys
import tempfile
import threading
import unittest
import zlib
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from droplet_tracker import api, contracts, history
from droplet_tracker.quality import RECORD
from test_droplet_results import make_case


class Operations(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.marker = make_case(self.root/"case")
        self.file = self.root/"input.json"
        history.write(self.file, contracts.read("examples/box.json"))
        self.req = api.load_request(self.file)

    def cli(self, *args):
        cmd = [sys.executable]
        if Path(sys.executable).stem.lower() == "pvpython":
            cmd.append("--disable-registry")
        p = subprocess.run(cmd+["-m", "droplet_tracker", *map(str, args)], capture_output=True, timeout=90)
        doc = contracts.loads(p.stdout.decode("utf-8"))
        self.assertEqual(p.returncode, doc.get("exit_code", 0), p.stderr)
        return doc

    def check(self, target, scope, name):
        return api.check(api.check_request(target, scope=scope, case_id="box-01", run_id=name,
                                           output_dir=self.root/name))

    def test_operations_and_identity(self):
        contracts.validate_shape(api.capabilities(), api.schema("capabilities"))
        self.assertEqual(self.cli("schema", "parameters", "--operation", "check"),
                         api.schema("parameters", operation="check"))
        valid = api.validate(api.derive(self.req, operation="validate", run_id="v1", output_dir="v1"))
        self.assertEqual(valid.exit_code, 0, valid.document)
        self.assertEqual(valid.document["quality_status"], "not_evaluated")
        self.assertFalse((valid.directory/"result.drops").exists())
        cli = self.cli("run", self.file, "--json")
        self.assertEqual(cli["exit_code"], 0, cli)
        self.assertFalse(cli["eligible_for_ranking"])
        self.assertEqual(cli["metrics"]["injected_tracked"]["value"], 63)
        self.assertEqual(cli["metrics"]["outlet_1_tracked"]["value"], 26)
        r = api.run(api.derive(self.req, run_id="r2", output_dir="r2"))
        self.assertEqual(r.exit_code, 0, r.document)
        self.assertEqual(r.document["metrics"], cli["metrics"])
        self.assertEqual(contracts.read(r.artifact("resolved_input")), contracts.read(valid.artifact("resolved_input")))
        for name in ("report", "evidence", "progress", "manifest", "request"):
            contracts.validate_shape(contracts.read(r.directory/(name+".json")), api.schema(name))
        self.assertEqual(contracts.read(r.artifact("manifest"))["seed"], 42)
        self.assertEqual(contracts.read(r.artifact("diagnostics"))["sample_pairs"], [[0., 0.]])
        self.marker.parent.rename(self.root/"unavailable")
        result = r.artifact("result")
        for section in ("summary", "geometry", "points", "particles", "trails"):
            self.assertEqual(api.read_result(result, section), api.read_result(self.root/"runs/r01/result.drops", section))
        with patch("track_particles.Flow", side_effect=AssertionError):
            for target, scope in ((result, "drops"), (r.directory, "bundle")):
                checked = self.check(target, scope, scope)
                self.assertEqual(checked.exit_code, 0, checked.document)
                self.assertEqual(checked.document["metrics"], cli["metrics"])
        (r.directory/"run.log").write_text("changed")
        self.assertEqual(self.check(r.directory, "bundle", "changed").exit_code, 2)
        self.assertEqual(api.run(self.req).exit_code, 1)
        self.assertEqual(contracts.read(self.root/"runs/r01/report.json"), cli)

    def test_replay_and_dependency_change(self):
        self.req["parameters"]["seed"] = None
        first = api.run(self.req)
        replay = api.replay_request(first.directory, operation="run", run_id="redo", output_dir=self.root/"redo")
        self.assertIsInstance(replay["parameters"]["seed"], int)
        repeat = api.run(replay)
        self.assertEqual(repeat.exit_code, 0, repeat.document)
        self.assertEqual(api.read_result(first.artifact("result")), api.read_result(repeat.artifact("result")))
        self.assertEqual(contracts.read(repeat.artifact("evidence"))["parent_run_id"], "r01")
        velocity = self.marker.parent/"0/U"
        velocity.write_bytes(velocity.read_bytes()+b"\n")
        pre = api.replay_request(first.directory, operation="validate", run_id="changed", output_dir=self.root/"v")
        self.assertEqual(api.validate(pre).document["stop_reason"], "replay.dependencies")
        report = first.directory/"report.json"
        history.write(report, dict(first.document, eligible_for_ranking=True))
        self.assertEqual(self.check(first.directory, "bundle", "forged").exit_code, 2)

    def test_output_race_and_timeout(self):
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(2) as pool:
            outputs = list(pool.map(api.run, [self.req, self.req]))
        self.assertEqual(sorted(v.exit_code for v in outputs), [0, 1], [v.document["errors"] for v in outputs])
        self.assertEqual(self.cli("run", self.file, "--timeout", "0.00001")["exit_code"], 1)
        history.write(self.file, api.derive(self.req, run_id="short", output_dir="short"))
        doc = self.cli("run", self.file, "--timeout", "0.00001")
        self.assertEqual((doc["exit_code"], doc["stop_reason"]), (130, "time_limit"))
        self.assertFalse((self.root/"short/result.drops").exists())

    def test_parallel_separate_outputs(self):
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(2) as pool:
            other = api.derive(self.req, run_id="other", output_dir="runs/other")
            outputs = list(pool.map(api.run, [self.req, other]))
        self.assertEqual([r.exit_code for r in outputs], [0, 0], [r.document["errors"] for r in outputs])
        self.assertEqual([history.bundle(r.directory)[0]["run_id"] for r in outputs], ["r01", "other"])
        self.assertEqual(outputs[0].document["metrics"], outputs[1].document["metrics"])

    def test_publication_failure_and_invalid_api_values(self):
        from droplet_app import catalog
        write = history.write
        def fail_report(path, body):
            if path.name == ".report":
                raise OSError("disk full")
            write(path, body)
        with patch("droplet_tracker.execution.write", side_effect=fail_report):
            failed = api.run(self.req)
        self.assertEqual(failed.exit_code, 3)
        self.assertFalse((failed.directory/"manifest.json").exists())
        self.assertFalse((failed.directory/"report.json").exists())
        self.assertEqual(catalog(failed.directory.parent), [])
        self.assertEqual(catalog(failed.directory), [])
        for i, value in enumerate((float("nan"), 10**900, -1)):
            req = api.derive(self.req, run_id=f"bad{i}", output_dir=f"bad{i}")
            req["parameters"]["time"]["dt_s"] = value
            self.assertEqual(api.run(req).exit_code, 1)

    def test_time_step_comparison(self):
        base = api.run(self.req)
        half = api.derive(self.req, case_id="half", run_id="half", output_dir="half")
        half["parameters"]["time"]["dt_s"] /= 2
        finer = api.run(half)
        self.marker.parent.rename(self.root/"removed")
        limits = dict(changed_terminal_ids=0, max_event_delta_s=1e-12, max_fraction_delta_pp=0)
        comparison = api.compare_steps(base.directory, finer.directory, limits=limits)
        self.assertEqual(comparison["quality_status"], "passed", comparison)
        self.assertEqual(sum(g["common_ids"] for g in comparison["groups"]), 63)
        self.assertEqual(comparison["groups"][-1]["common_deposits"], 3)
        self.assertEqual(api.compare_steps(base.directory, finer.directory)["quality_status"], "not_evaluated")
        with self.assertRaises(ValueError):
            api.compare_steps(base.directory, base.directory)

    def test_busy_progress_sample(self):
        read = contracts.read
        def busy(path):
            if Path(path).name == "step.json":
                raise PermissionError("reader sharing violation")
            return read(path)
        with patch.object(contracts, "read", side_effect=busy):
            run = api.run(self.req)
        self.assertEqual(run.exit_code, 0, run.document)
        info = read(run.artifact("diagnostics"))
        self.assertTrue(info["random_generator"])
        self.assertIn(info["vtk"], read(run.artifact("manifest"))["environment"])

    def test_intake_rejection_and_cancel(self):
        self.file.write_text('{"case_id":"bad","case_id":"bad2"}')
        doc = self.cli("run", self.file, "--tracking-id", "external")
        self.assertEqual((doc["kind"], doc["tracking_id"]), ("intake_error", "external"))
        self.assertFalse((self.root/"runs").exists())
        invalid = api.derive(self.req)
        invalid["parameters"]["time"]["dt_s"] = False
        r = api.run(invalid)
        self.assertEqual(r.exit_code, 1)
        self.assertEqual(r.document["errors"][0]["path"], "/parameters/time/dt_s")
        self.assertFalse((r.directory/"manifest.json").exists())
        stop = threading.Event()
        stop.set()
        r = api.run(api.derive(self.req, run_id="stop", output_dir="stop"), cancel=stop)
        self.assertEqual(r.exit_code, 130)
        self.assertFalse((r.directory/"result.drops").exists())
        with patch("droplet_tracker.execution.Job.compute", side_effect=RuntimeError("failed")):
            failed = api.run(api.derive(self.req, run_id="f", output_dir="f"))
        self.assertEqual(failed.exit_code, 3)
        self.assertTrue(failed.artifact("manifest").exists())

    def test_closed_balance_with_outside_is_failure(self):
        r = api.run(self.req)
        path = r.artifact("result")
        s = api.read_result(path)
        with closing(sqlite3.connect(path)) as db:
            raw = bytearray(zlib.decompress(db.execute("SELECT data FROM points WHERE g=0 AND frame=-2").fetchone()[0]))
            birth, end, fate, patch_id = RECORD.unpack_from(raw)
            self.assertIn(fate, (5, 6))
            RECORD.pack_into(raw, 0, birth, end, 4, -1)
            for t, row in zip(s["times"], s["groups"][0]["inventory"]):
                if t >= end:
                    row[fate] -= 1
                    row[4] += 1
            db.execute("UPDATE points SET data=? WHERE g=0 AND frame=-2", (zlib.compress(raw),))
            db.execute("UPDATE metadata SET value=? WHERE key='summary'", (zlib.compress(json.dumps(s).encode()),))
            db.commit()
        result = self.check(path, "drops", "audit")
        self.assertEqual(result.exit_code, 2)
        self.assertEqual(result.document["stop_reason"], "quality.outside")
        self.assertFalse(result.document["eligible_for_ranking"])
