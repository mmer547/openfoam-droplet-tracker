"""Shared operation lifecycle. Only the child process imports NumPy and VTK."""
import json
import math
import os
import platform
import sqlite3
import struct
import subprocess
import sys
import tempfile
import time
import traceback
import zlib
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from . import contracts as io, history, quality
from .contracts import Invalid, TOOL, VERSION
from .droplet_results import prepare, resolve_gas, sampling_settings
from .gas_properties import gas_properties
from .history import write
from .study import Study, overridden

STATES = {0: "completed", 1: "rejected", 2: "completed", 3: "failed", 130: "cancelled"}


def environment():
    # platform.platform() starts a slow WMI query on recent Windows Python builds.
    system = ("Windows-"+".".join(map(str, sys.getwindowsversion().platform_version))
              if sys.platform == "win32" else platform.platform())
    return system+" Python "+platform.python_version()


@dataclass
class Outcome:
    document: dict
    directory: Path = None

    @property
    def exit_code(self):
        return self.document["exit_code"]

    def artifact(self, role):
        for item in self.document.get("artifacts", []):
            if item["role"] == role:
                return self.directory/item["path"]
        raise KeyError(role)


def intake(message, tracking_id=None):
    if not isinstance(tracking_id, str) or not io.IDENTIFIER.fullmatch(tracking_id):
        tracking_id = None
    return Outcome(dict(schema_version="1.1", kind="intake_error", tool=TOOL, tracking_id=tracking_id or None,
                        exit_code=1, code="input.intake", message=str(message) or "Unreadable request",
                        hint="UTF-8 JSON、版、識別子と操作名を確認してください。", retryable=False))


def issue(code, message, path=None, hint="run.log と入力条件を確認してください。", retryable=False):
    return dict(code=code, message=message or code, path=path, hint=hint, retryable=retryable)


def report(identity, operation, code, reason, errors, warnings, metrics):
    evaluated = operation != "validate" and code in (0, 2)
    return dict(**identity, operation=operation, schema_version="1.0", tool_version=VERSION,
                execution_status=STATES[code], exit_code=code, stop_reason=reason,
                convergence_status="not_applicable" if evaluated else "not_evaluated",
                validation_status="not_evaluated", eligible_for_ranking=False,
                quality_status=("passed" if code == 0 else "failed") if evaluated else "not_evaluated",
                errors=errors, warnings=warnings, metrics=metrics, artifacts=[])


def identified(request):
    return (isinstance(request, dict) and request.get("schema_version") == "1.0"
            and request.get("tool") == TOOL and request.get("operation") in io.OPERATIONS
            and all(isinstance(request.get(k), str) and io.IDENTIFIER.fullmatch(request[k])
                    for k in ("case_id", "run_id")))


def reserve(base, name):
    if not isinstance(name, str) or not name.strip() or "\0" in name:
        raise Invalid("Invalid output_dir", "/output_dir")
    path = (base/name).absolute()
    if any(p.is_reserved() or p.is_symlink() or getattr(p, "is_junction", lambda: False)()
           for p in (path, *path.parents)):
        raise Invalid("Unsafe output path", "/output_dir")
    try:
        path = path.resolve()
        path.mkdir(parents=True, exist_ok=False)
    except (OSError, ValueError) as exc:
        raise Invalid(str(exc), "/output_dir", "output.unavailable", "未使用の保存先を指定してください。") from exc
    return path


class Cancelled(Exception):
    pass


class Job:
    def __init__(self, folder, identity, cancel, callback, started, timeout):
        self.folder, self.identity = folder, identity
        self.cancel, self.callback, self.started = cancel, callback, started
        self.deadline = started+timeout if timeout is not None else None
        self.step = None

    def poll(self):
        if self.cancel is not None and self.cancel.is_set():
            raise Cancelled("cancelled")
        if self.deadline is not None and time.monotonic() >= self.deadline:
            raise Cancelled("time_limit")

    def progress(self, stage, **monitors):
        body = dict(schema_version="1.1", **self.identity, stage=stage, elapsed_s=time.monotonic()-self.started,
                    iteration=None, monitors={k: dict(value=v, unit="s" if k == "time_s" else "1")
                                              for k, v in monitors.items()})
        write(self.folder/"progress.json", body)
        if self.callback:
            self.callback(body)

    def compute(self, form, operation, log, count, total):
        with tempfile.TemporaryDirectory(dir=self.folder) as tmp:
            work = Path(tmp)
            write(work/"form.json", dict(form, operation=operation))
            cmd = [sys.executable]
            if Path(sys.executable).stem.lower() == "pvpython":
                cmd.append("--disable-registry")
            cmd += ["-m", "droplet_tracker.worker", str(work)]
            self.progress("preflight", groups=count, planned=total)
            self.poll()
            proc = subprocess.Popen(cmd, cwd=Path(__file__).resolve().parents[1], stdin=subprocess.DEVNULL,
                                    stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONIOENCODING="utf-8"))
            try:
                while proc.poll() is None:
                    self.poll()
                    # Windows can deny opens while the writer atomically replaces this
                    # optional sample. Poll again, never discard a calculation over it.
                    try:
                        step = io.read(work/"step.json")
                    except (FileNotFoundError, PermissionError):
                        step = None
                    if step and step != self.step:
                        self.step = step
                        self.progress("tracking", group=step["group"], groups=count,
                                      time_s=step["time"], planned=total)
                    time.sleep(.05)
            finally:
                if proc.poll() is None:
                    proc.terminate()
                proc.wait()
            if proc.returncode:
                if (work/"failure.json").exists():
                    failure = io.read(work/"failure.json")
                    if failure["rejected"]:
                        raise Invalid(failure["message"], "/parameters", "input.preflight")
                    raise RuntimeError(failure["message"])
                raise RuntimeError(f"Calculation worker exited with {proc.returncode}")
            info = io.read(work/"info.json")
            if operation == "run":
                history.publish_file(work/"result.drops", self.folder/".completed")
            return info


def dependencies(paths, poll):
    return [dict(path=str(path), revision="sha256:"+history.digest(path, poll)) for path in paths]


def evidence(result, files, checks, parent_run):
    reasons = []
    for key, code, text in (
        ("convergence_status", "integration.noniterative" if result["convergence_status"] == "not_applicable"
         else "integration.unevaluated", "No iterative residual test for the droplet step. Upstream convergence unknown."),
        ("validation_status", "experiment.missing", "No experiment with approved acceptance limits attached."),
        ("quality_status", "quality.unavailable", "No completed inventory audit."),
        ("eligible_for_ranking", "ranking.excluded", "No approved objective and experimental validation.")):
        if result[key] in (False, "not_evaluated", "not_applicable"):
            reasons.append(dict(field=key, code=code, message=text))
    e = dict(schema_version="1.1", tool=TOOL, case_id=result["case_id"], run_id=result["run_id"],
             native_exit_code=None, reasons=reasons, files=files, checks=checks)
    if parent_run:
        e["parent_run_id"] = parent_run
    return e


def publish(job, result, manifest, checks, parent_run):
    folder = job.folder
    job.progress(result["execution_status"])
    pending = folder/".manifest"
    if manifest is not None:
        io.validate_shape(manifest, io.schema("manifest"))
        write(pending, manifest)
    files = []
    for role, name in history.FILES.items():
        source = pending if role == "manifest" else folder/name
        if source.is_file():
            result["artifacts"].append(dict(role=role, path=name))
            files.append(dict(path=name, sha256=history.digest(source)))
    e = evidence(result, files, checks, parent_run)
    io.validate_shape(e, io.schema("evidence"))
    write(folder/"evidence.json", e)
    result["artifacts"].append(dict(role="evidence", path="evidence.json"))
    io.validate_shape(result, io.schema("report"))
    write(folder/".report", result)
    if manifest is not None:
        history.publish_file(pending, folder/"manifest.json")
    try:
        history.publish_file(folder/".report", folder/"report.json")
    except BaseException:
        if manifest is not None and not (folder/"report.json").exists():
            history.publish_file(folder/"manifest.json", pending)
        raise
    return Outcome(result, folder)


def offline(p, job):
    target = Path(p["target"])
    if not target.exists() or (p["scope"] == "drops" and not target.is_file()):
        raise Invalid("Saved result not found", "/parameters/target")
    previous = None
    if p["scope"] == "bundle":
        try:
            previous, _, _ = history.bundle(target, job.poll)
        except Invalid as exc:
            raise quality.Violation("bundle", str(exc)) from exc
        target = target/"result.drops"
    q = quality.audit(target, poll=job.poll)
    if previous:
        quality.require(dict(q, positions_checked=False) == io.read(target.parent/"quality.json") and quality.metrics(q) == previous["metrics"],
                        "comparison", "Saved quality and metrics disagree")
    return q, dependencies([target], job.poll)


def plan(p):
    c = io.to_form(p)
    marker = Path(c["case"])
    paths = history.case_files(marker, c["engine"])
    groups = prepare(resolve_gas(c, gas_properties(marker)))
    workers, cache = sampling_settings(c, groups)
    for g in groups:
        n = g["count"]
        if n and c["start"]+c["duration"]*((n-1)/n) >= c["end"]:
            raise Invalid("Release time exceeds time precision", "/parameters/time")
    total = sum(g["count"] for g in groups)
    estimated_frames = max(1, math.ceil((c["end"]-c["start"])/c["dt"] /
                                       max(1, math.ceil(c["interval"]/c["dt"]-1e-10))))
    sources = c.get("sources", [dict(shape="inlet")])
    seeds = [str(c["seed"]+i) if g["count"] and sources[g.get("source", 0)]["shape"] != "point" else None
             for i, g in enumerate(groups)]
    info = dict(workers_used=workers, cache_used=cache, group_seeds=seeds, planned=total,
                estimated_frames=estimated_frames, position_bytes_upper_bound=total*estimated_frames*56,
                largest_group=max(g["count"] for g in groups))
    return c, paths, info


def execute(request, operation, *, tracking_id=None, cancel=None, progress=None, timeout=None,
            invocation="python-api", study=None, policy=None, parent=None, reason=None, overrides=None,
            retry_of=None, replay_of=None):
    if not identified(request):
        return intake("Unknown tool, version, identifiers or operation", tracking_id)
    identity = {k: request[k] for k in ("tool", "case_id", "run_id")}
    op = request["operation"]
    base = getattr(request, "base", Path.cwd())
    started = time.monotonic()
    start_date = datetime.now(timezone.utc).isoformat()
    warnings, errors, checks, metrics = [], [], [], {}
    try:
        if op != operation:
            raise Invalid("Operation mismatch", "/operation")
        if timeout is not None and (type(timeout) not in (int, float) or not math.isfinite(timeout) or timeout <= 0):
            raise Invalid("Expected positive finite timeout")
        folder = reserve(base, request.get("output_dir"))
    except Invalid as exc:
        return Outcome(report(identity, op, 1, exc.code, [issue(exc.code, str(exc), exc.path, exc.hint)], [], {}))

    def result(code, reason):
        return report(identity, op, code, reason, errors, warnings, metrics)

    def check(code, detail, status="passed", required=True):
        checks.append(dict(code=code, required=required, status=status, detail=detail))

    job = Job(folder, identity, cancel, progress, started, timeout)
    manifest = None
    parent_run = None
    reserved = False
    info = dict(request_base=str(base), python=platform.python_version())
    try:
        with (folder/"run.log").open("xb") as log:
            log.write(f"{start_date} {op}\n".encode())
            log.flush()
            try:
                job.progress("input")
                job.poll()
                io.validate_shape(dict(request), io.schema("request"))
                try:
                    json.dumps(request, ensure_ascii=False, allow_nan=False).encode("utf-8")
                except (TypeError, ValueError, RecursionError) as exc:
                    raise Invalid(str(exc), "/parameters", "input.json") from exc
                write(folder/"request.json", request)
                try:
                    if policy is not None:
                        if study is not None or not parent:
                            raise Invalid("Pass --parent with --policy")
                        study = Study(policy, parent=parent)
                    elif parent is not None:
                        raise Invalid("Pass --policy with --parent")
                    overrides = overrides or getattr(request, "overrides", {})
                    if isinstance(overrides, list):
                        pairs = [value.split("=", 1) for value in overrides]
                        overrides = {key: io.loads(value) for key, value in pairs}
                        if len(pairs) != len(overrides):
                            raise Invalid("Duplicate override")
                    reason = reason or getattr(request, "reason", None)
                    if (reason or overrides or retry_of) and study is None:
                        raise Invalid("Overrides and provenance require an operator study policy")
                    params = request["parameters"]
                    if overrides:
                        io.validate_shape(params, io.schema("parameters", op), "/parameters")
                        params = overridden(params, overrides)
                    p = io.normalize(params, op, base)
                    replay_of = replay_of or getattr(request, "replay_of", None)
                    if replay_of:
                        if study is not None or op == "check":
                            raise Invalid("Replay requires a standalone run or validate request")
                        try:
                            old, original, frozen = history.bundle(replay_of, job.poll)
                        except (ValueError, OSError, KeyError, TypeError) as exc:
                            raise Invalid(str(exc), code="replay.bundle") from exc
                        if (p != frozen or identity["case_id"] != old["case_id"] or
                                identity["run_id"] == old["run_id"] or original["tool_version"] != VERSION):
                            raise Invalid("Replay requires identical resolved inputs, tool and case with a new run ID",
                                          "/parameters", "replay.mismatch")
                        parent_run = old["run_id"]
                        info["replay_of"] = str(Path(replay_of).resolve())
                    if op != "check":
                        form, paths, details = plan(p)
                        info.update(details)
                    if study is not None:
                        parent_manifest, changes = study.compare(request, p, info, reason, job.poll)
                        parent_run = retry_of or parent_manifest["run_id"]
                        remaining = study.reserve(request, p, parent_manifest, retry_of)
                        reserved = True
                        job.deadline = min(job.deadline or math.inf, time.monotonic()+remaining)
                        info.update(study=study.policy, policy_sha256=study.fingerprint, overrides=overrides,
                                    retry_of=retry_of)
                except Invalid:
                    raise
                except (ValueError, OSError, ArithmeticError) as exc:
                    raise Invalid(str(exc), "/parameters") from exc
                check("input.valid", "Accepted parameters 1.0")
                write(folder/"resolved_input.json", p)
                deps = []
                seed_used = any(v is not None for v in info.get("group_seeds", []))
                manifest = dict(schema_version="1.0", **identity, operation=op, tool_version=VERSION,
                                started_at=start_date, duration_s=0, invocation=invocation,
                                environment=environment(),
                                solver="not_applicable" if op != "run" else f"{TOOL} {VERSION} sphereDrag",
                                parallelism=info.get("workers_used", 1), seed=p.get("seed") if seed_used else None,
                                parent_case_id=None, changes=[], request="request.json", log="run.log",
                                report="report.json", resolved_input="resolved_input.json",
                                coordinate_system="OpenFOAM Cartesian XYZ", unit_system="SI",
                                dependencies=deps, criteria=quality.CRITERIA if op != "validate" else ["input checks"])
                if op == "check":
                    job.progress("audit")
                    check("scope.external_inputs", "Offline inspection cannot establish current flow identity",
                          "not_evaluated", False)
                    if p["scope"] == "drops":
                        check("scope.history", "No original manifest or checksums verified", "not_evaluated", False)
                    try:
                        q, references = offline(p, job)
                        deps.extend(references)
                    except (Invalid, quality.Violation):
                        raise
                    except (ValueError, TypeError, IndexError, KeyError, StopIteration, OverflowError,
                            sqlite3.Error, FileNotFoundError, zlib.error, struct.error) as exc:
                        raise quality.Violation("unreadable", str(exc)) from exc
                else:
                    job.progress("fingerprint")
                    before = history.stamp(paths)
                    deps.extend(dependencies(paths, job.poll))
                    if replay_of and deps != original["dependencies"]:
                        raise Invalid("Replay input files changed", "/parameters/case_file", "replay.dependencies")
                    if study is not None:
                        manifest.update(parent_case_id=parent_manifest["case_id"], changes=changes)
                        if deps != parent_manifest["dependencies"]:
                            raise Invalid("Parent dependencies changed", "/parameters/case_file", "study.dependencies")
                    info.update(job.compute(form, op, log, len(info["group_seeds"]), info["planned"]))
                    manifest["environment"] += f" NumPy {info['numpy']} VTK {info['vtk']}"
                    if info.get("paraview"):
                        manifest["environment"] += " ParaView "+info["paraview"]
                    if replay_of and manifest["environment"] != original["environment"]:
                        warnings.append(issue("replay.environment", "Runtime versions differ from the original"))
                    if history.stamp(history.case_files(Path(form["case"]), form["engine"])) != before:
                        raise RuntimeError("Input files changed during execution")
                    check("input.preflight", "Mesh, patch, time range and injection checks completed")
                    if op == "run":
                        job.progress("audit")
                        q = quality.audit(folder/".completed", deep=False, poll=job.poll)
                job.poll()
                job.progress("saving")
                if op == "validate":
                    code, reason = 0, "input_valid"
                    check("tracking.interpolation", "Remaining fields and interpolated values checked during run",
                          "not_evaluated", False)
                else:
                    write(folder/"quality.json", q)
                    metrics = quality.metrics(q)
                    check("inventory.balance", f"{len(q['groups'])} groups, {q['frames']} frames")
                    check("inventory.positions", "All stored particle positions checked" if q["positions_checked"]
                          else "Use check for independent verification of stored positions",
                          "passed" if q["positions_checked"] else "not_evaluated", False)
                    check("time.coverage", f"Evaluated through {q['end_s']} s")
                    check("tracking.time_step", "Requires a separate run with a finer step", "not_evaluated", False)
                    if q["outside"]:
                        raise quality.Violation("outside", f"{q['outside']} untracked particles")
                    check("quality.outside", "0")
                    for key in ("boundary", "inlet_escape"):
                        if q["totals"].get(key, {}).get("tracked"):
                            warnings.append(issue("tracking."+key, f"Particles terminated at {key}"))
                    if any(g["midpoint_fallbacks"] for g in q["groups"]):
                        warnings.append(issue("tracking.midpoint_fallback", "Some steps used start evaluation"))
                    code, reason = 0, "end_time" if op == "run" else "checked"
            except Invalid as exc:
                code, reason = 1, exc.code
                errors.append(issue(reason, str(exc), exc.path, exc.hint))
                check(reason, str(exc) or reason, "failed")
            except quality.Violation as exc:
                code, reason = 2, exc.code
                errors.append(issue(reason, str(exc)))
                check(reason, str(exc) or reason, "failed")
            except (Cancelled, KeyboardInterrupt) as exc:
                code, reason = 130, str(exc) or "cancelled"
                errors.append(issue(reason, "Execution cancelled"))
            except Exception as exc:
                code, reason = 3, "execution.failed"
                errors.append(issue(reason, str(exc), retryable=isinstance(exc, (TimeoutError, BlockingIOError))))
                log.write(traceback.format_exc().encode("utf-8"))
            log.write((reason+"\n").encode())
        if code in (0, 2) and op == "run" and (folder/".completed").exists():
            history.publish_file(folder/".completed", folder/"result.drops")
        if manifest:
            selections = {k: info[k] for k in ("steady", "flow_times", "sample_pairs", "gas_properties") if k in info}
            write(folder/"inputs.json", dict(dependencies=manifest["dependencies"], **selections))
            write(folder/"diagnostics.json", info)
            manifest["duration_s"] = time.monotonic()-started
        if errors:
            write(folder/"issues.json", dict(errors=errors))
        outcome = publish(job, result(code, reason), manifest, checks, parent_run)
    except (Exception, KeyboardInterrupt) as exc:
        code, reason = (130, "cancelled") if isinstance(exc, KeyboardInterrupt) else (3, "output.failed")
        errors.append(issue(reason, str(exc)))
        outcome = Outcome(result(code, reason), folder)
    if reserved:
        study.finish(outcome.document)
    return outcome
