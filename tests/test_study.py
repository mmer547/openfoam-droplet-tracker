import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from droplet_tracker import api, contracts, history
from test_droplet_results import make_case


class StudyTests(unittest.TestCase):
    def test_study(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_case(root/"case")
            history.write(root/"request.json", contracts.read("examples/box.json"))
            policy = contracts.read("examples/study.json")
            history.write(root/"study.json", policy)
            base = api.load_request(root/"request.json")
            baseline = api.run(base)
            self.assertEqual(baseline.exit_code, 0, baseline.document)
            study = api.open_study(root/"study.json")
            key = "/parameters/sources/1/mass_rate/value"

            def variant(case, rate):
                return study.derive(base, case_id=case, reason="rate study", overrides={key: rate})

            case = variant("box-02", .003)
            def execute(c, **opts):
                return api.run(study.request(c, operation="run"), study=study, **opts)

            self.assertEqual(execute(variant("box-02", .004)).exit_code, 1)
            modified = variant("box-02", .003)
            modified["parameters"]["seed"] = 10
            self.assertEqual(execute(modified).exit_code, 1)
            self.assertEqual(api.validate(study.request(case, operation="validate"), study=study).exit_code, 0)
            outcome = execute(case)
            self.assertEqual(outcome.exit_code, 0, outcome.document)
            self.assertAlmostEqual(outcome.document["metrics"]["outlet_1_kg"]["value"], 1.5021362830044412e-6, places=17)
            m = contracts.read(outcome.artifact("manifest"))
            self.assertEqual(m["parent_case_id"], "box-01")
            self.assertEqual(m["changes"], [dict(path=key, before=2e-6, after=3e-6, reason="rate study")])
            self.assertEqual(execute(case).exit_code, 1)
            second = variant("box-03", .0025)
            with patch("droplet_tracker.execution.Job.compute", side_effect=TimeoutError("temporary")):
                failed = execute(second)
                self.assertEqual(failed.exit_code, 3)
                self.assertEqual(execute(second, retry_of=failed.document["run_id"]).exit_code, 3)
            self.assertEqual(execute(variant("box-04", .0028)).exit_code, 1)
            with closing(sqlite3.connect(study.ledger)) as db:
                self.assertEqual(db.execute("SELECT count(*) FROM attempts WHERE code=3").fetchone()[0], 2)
