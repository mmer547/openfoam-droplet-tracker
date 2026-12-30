"""Bounded, local parameter studies. Policy and parent are chosen by the operator."""
import json
import re
import sqlite3
import time
import uuid
from contextlib import closing
from copy import deepcopy
from pathlib import Path

from .contracts import Invalid, read
from .history import bundle, digest


def allowed(condition, message, path=None):
    if not condition:
        raise Invalid(message, path, "study.rejected", "基準ケース、許可範囲、試行履歴と上限を確認してください。")


def variable(p, pointer):
    if pointer == "/parameters/time/dt_s":
        return p["time"], "dt_s", "s", None
    match = re.fullmatch(r"/parameters/sources/(0|[1-9][0-9]*)/(mass_rate|mass)/value", pointer)
    allowed(match, "Unsupported study variable", pointer)
    try:
        src = p["sources"][int(match[1])]
        q = src[match[2]]
        return q, "value", q["unit"], src["id"]
    except (KeyError, IndexError):
        raise Invalid("Missing study variable", pointer) from None


def overridden(p, changes):
    values = deepcopy(p)
    for path, value in changes.items():
        entry, key, _, _ = variable(values, path)
        entry[key] = value
    return values


class Study:
    def __init__(self, path, *, parent=None):
        self.path = Path(path).resolve()
        self.policy = read(self.path)
        rules = self.policy
        allowed(isinstance(rules, dict) and isinstance(rules.get("parent"), str), "Missing study parent")
        self.parent = (self.path.parent/rules["parent"]).resolve()
        allowed(parent is None or Path(parent).resolve() == self.parent, "Different study parent")
        self.ledger = self.path.with_suffix(self.path.suffix+".sqlite")
        self.fingerprint = digest(self.path)
        allowed(isinstance(rules.get("variables"), dict) and rules["variables"], "Missing variables")
        for key in ("max_cases", "max_attempts", "max_retries", "max_seconds", "max_parallel",
                    "max_workers", "max_particles", "max_position_bytes"):
            allowed(type(rules.get(key)) is int and rules[key] >= (0 if key == "max_retries" else 1),
                    f"Invalid {key}")

    def derive(self, base, *, case_id, reason, overrides):
        from .api import Request
        case = Request(deepcopy(dict(base)), getattr(base, "base", Path.cwd()))
        case["case_id"] = case_id
        case.reason, case.overrides = reason, deepcopy(overrides)
        return case

    def request(self, case, *, operation):
        run_id = uuid.uuid4().hex
        request = deepcopy(case)
        request.update(operation=operation, run_id=run_id, output_dir=str(self.path.parent/"runs"/run_id))
        return request

    def compare(self, request, p, info, reason, poll):
        allowed(request["operation"] in ("validate", "run") and isinstance(reason, str) and reason.strip(),
                "A study needs a reason and a tracking request")
        allowed(digest(self.path) == self.fingerprint and read(self.path) == self.policy, "Study policy changed")
        try:
            report, m, base = bundle(self.parent, poll)
        except (ValueError, KeyError, OSError, TypeError) as exc:
            raise Invalid(f"Cannot verify parent: {exc}", code="study.parent") from exc
        allowed(report["exit_code"] == 0 and report["quality_status"] == "passed", "Parent quality failed")
        allowed(request["case_id"] != m["case_id"] and request["run_id"] != m["run_id"], "Parent self-reference")
        changes = []
        for path, rule in self.policy["variables"].items():
            old, key, unit, source = variable(base, path)
            current, _, _, _ = variable(p, path)
            allowed(isinstance(rule, dict) and rule.get("unit") == unit and rule.get("source_id") == source,
                    "Variable identity mismatch", path)
            value = current[key]
            allowed(all(type(rule.get(k)) in (float, int) for k in ("min", "max"))
                    and rule["min"] <= value <= rule["max"], "Variable outside allowed range", path)
            if old[key] != value:
                changes.append(dict(path=path, before=old[key], after=value, reason=reason))
                old[key] = value
        allowed(base == p, "Fixed conditions changed", "/parameters")
        allowed(changes, "No parameter changed")
        for actual, limit in [("workers_used", "max_workers"), ("planned", "max_particles"),
                              ("position_bytes_upper_bound", "max_position_bytes")]:
            allowed(info[actual] <= self.policy[limit], f"Exceeded {limit}")
        return m, changes

    def reserve(self, request, p, parent, retry_of):
        policy = self.policy
        signature = json.dumps([self.fingerprint, parent["run_id"], parent["dependencies"],
                                digest(self.parent/"resolved_input.json")], sort_keys=True)
        params = json.dumps(p, sort_keys=True)
        op, case, run = (request[k] for k in ("operation", "case_id", "run_id"))
        with closing(sqlite3.connect(self.ledger)) as db, db:
            db.execute("BEGIN IMMEDIATE")
            db.execute("CREATE TABLE IF NOT EXISTS policy (signature TEXT, started REAL)")
            db.execute("CREATE TABLE IF NOT EXISTS attempts (run TEXT PRIMARY KEY, case_id TEXT, operation TEXT,"
                       "params TEXT, retry_of TEXT, started REAL, ended REAL, code INTEGER, reason TEXT, retryable INTEGER)")
            now = time.time()
            db.execute("INSERT INTO policy SELECT ?,? WHERE NOT EXISTS(SELECT 1 FROM policy)", (signature, now))
            original, start = db.execute("SELECT * FROM policy").fetchone()
            allowed(signature == original, "Policy or parent changed")
            remaining = policy["max_seconds"]-(now-start)
            allowed(remaining > 0 and now >= start, "Study time limit")
            rows = db.execute("SELECT run,case_id,operation,params,code,retryable FROM attempts ORDER BY rowid").fetchall()
            allowed(all(r[0] != run for r in rows), "Repeated run ID")
            allowed(sum(r[4] is None for r in rows) < policy["max_parallel"], "Parallel limit")
            allowed(len({r[1] for r in rows} | {case}) <= policy["max_cases"], "Case limit")
            allowed(all(r[3] == params for r in rows if r[1] == case), "Case ID reused with different inputs")
            allowed(all(r[1] == case for r in rows if r[3] == params), "New case ID for an existing trial")
            if op == "run":
                runs = [r for r in rows if r[2] == "run"]
                allowed(len(runs) < policy["max_attempts"], "Attempt limit")
                previous = [r for r in runs if r[1] == case]
                if previous or retry_of:
                    allowed(previous and previous[-1][0] == retry_of and previous[-1][5]
                            and len(previous) <= policy["max_retries"], "Retry forbidden")
            else:
                allowed(not retry_of, "Retry is for runs only")
            db.execute("INSERT INTO attempts VALUES (?,?,?,?,?,?,NULL,NULL,NULL,NULL)",
                       (run, case, op, params, retry_of, now))
            return remaining

    def finish(self, result):
        with closing(sqlite3.connect(self.ledger)) as db, db:
            db.execute("UPDATE attempts SET ended=?,code=?,reason=?,retryable=? WHERE run=?",
                       (time.time(), result["exit_code"], result["stop_reason"],
                        any(e["retryable"] for e in result["errors"]), result["run_id"]))
