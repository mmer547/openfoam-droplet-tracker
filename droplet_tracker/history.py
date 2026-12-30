"""Local run artifacts, external input identities and read-only bundle verification."""
import hashlib
import json
import re
import time
import uuid
from pathlib import Path

from .contracts import Invalid, TOOL, read, schema, validate_shape
from .gas_properties import _file, _text, steady_case
from .quality import require

FILES = {"request": "request.json", "resolved_input": "resolved_input.json", "inputs": "inputs.json",
         "diagnostics": "diagnostics.json", "result": "result.drops", "quality": "quality.json",
         "log": "run.log", "manifest": "manifest.json", "issues": "issues.json"}


def publish_file(pending, path, *, replace=False):
    # Windows readers can temporarily deny a rename even after the writer closed.
    for delay in (.005, .01, .02, .04, .08, .16, None):
        try:
            return pending.replace(path) if replace else pending.rename(path)
        except PermissionError:
            if delay is None:
                raise
            time.sleep(delay)


def write(path, data):
    pending = path.with_name("."+uuid.uuid4().hex+".tmp")
    try:
        pending.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2)+"\n", encoding="utf-8")
        publish_file(pending, path, replace=True)
    finally:
        pending.unlink(missing_ok=True)


def digest(path, poll=lambda: None):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            poll()
            sha.update(chunk)
    return sha.hexdigest()


def stamp(paths):
    return {str(p): (st.st_size, st.st_mtime_ns) for p in paths for st in [p.stat()]}


def case_files(marker, engine):
    root = marker.parent
    mesh = root/"constant/polyMesh"
    if marker.suffix.lower() != ".foam" or not marker.is_file():
        raise Invalid("Select an existing named .foam file", "/parameters/case_file")
    files = {marker}
    for name in ("points", "faces", "owner", "neighbour", "boundary"):
        if not _file(mesh/name):
            raise Invalid(f"Missing polyMesh/{name}", "/parameters/case_file")
    files.update(p for p in mesh.iterdir() if p.is_file())
    for name in ("system/controlDict", "system/fvSchemes", "constant/physicalProperties",
                 "constant/transportProperties", "constant/thermophysicalProperties"):
        path = _file(root/name)
        if path:
            files.add(path)
    times = []
    for folder in root.iterdir():
        if not folder.is_dir():
            continue
        try:
            t = float(folder.name)
        except ValueError:
            continue
        if _file(folder/"U"):
            times.append((t, folder))
    if not times:
        raise Invalid("Velocity field U is missing", "/parameters/case_file")
    times.sort()
    if steady_case(marker):
        times = times[-1:]
    for _, folder in times:
        field = _file(folder/"U")
        header = _text(field, 16384).split("internalField", 1)[0]
        units = re.search(r"\bdimensions\s*\[([^\]]+)\]", header)
        if (not units or units[1].split() != "0 1 -1 0 0 0 0".split() or
                not re.search(r"\bclass\s+volVectorField\s*;", header)):
            raise Invalid(f"{folder.name}/U must be a velocity vector in m/s", "/parameters/case_file")
        files.add(field)
        for name in ("rho", "nu", "mu"):
            path = _file(folder/name)
            if path:
                files.add(path)
    if engine != "vtk":
        export = root/"postProcessing/trackerCellPoint"
        files.update(export.glob("*/U.dat"))
        files.update((export/"patches").glob("*.dat"))
        files.update(export/name for name in ("points.dat", "tets.dat"))
        if engine == "parcel":
            files.add(export/"volumes.dat")
    return sorted(files)


def bundle(folder, poll=lambda: None):
    """Use the fixed layout. Never follow an arbitrary path from an incoming report."""
    folder = Path(folder).resolve()
    def local(name):
        path = folder/name
        require(path.resolve().parent == folder and path.is_file() and not path.is_symlink(),
                "artifact", f"Missing or unsafe file: {name}")
        return path

    docs = {}
    for key in ("request", "report", "manifest", "evidence", "progress"):
        docs[key] = read(local(key+".json"))
        validate_shape(docs[key], schema(key))
    r = docs["report"]
    require(r["operation"] == "run" and r["tool"] == TOOL and r["exit_code"] in (0, 2),
            "bundle", "Expected a completed tracking run")
    require(r["execution_status"] == docs["progress"]["stage"] == "completed"
            and r["quality_status"] == ("passed" if r["exit_code"] == 0 else "failed")
            and r["convergence_status"] == "not_applicable" and r["validation_status"] == "not_evaluated"
            and r["eligible_for_ranking"] is False and bool(r["errors"]) == bool(r["exit_code"]),
            "status", "Inconsistent completion, quality or ranking decision")
    for name, doc in docs.items():
        keys = ("tool", "case_id", "run_id") if name in ("progress", "evidence") else (
            "tool", "case_id", "run_id", "operation", "schema_version")
        require(all(doc[k] == r[k] for k in keys), "identity", name)
    m = docs["manifest"]
    require(m["tool_version"] == r["tool_version"] and all(m[k] == k+".json"
            for k in ("request", "resolved_input", "report")) and m["log"] == "run.log",
            "manifest", "Inconsistent manifest references")
    entries = r["artifacts"]
    expected = {**FILES, "evidence": "evidence.json"}
    actual = {item["role"]: item["path"] for item in entries}
    require(len(entries) == len(actual) and all(expected.get(k) == v for k, v in actual.items())
            and set(expected)-set(actual) <= {"issues"}, "artifact", "Unexpected artifact set")
    e = docs["evidence"]
    files = {item["path"]: item["sha256"] for item in e["files"]}
    require(len(files) == len(e["files"]) and set(files) == set(actual.values())-{"evidence.json"},
            "artifact", "Incomplete checksums")
    for name, checksum in files.items():
        require(digest(local(name), poll) == checksum, "checksum", name)
    checks = {x["code"]: x["status"] for x in e["checks"] if x["required"]}
    required = {"input.valid", "input.preflight", "time.coverage", "inventory.balance", "quality.outside"}
    require(required.issubset(checks) and len(checks) == sum(x["required"] for x in e["checks"]),
            "evidence", "Missing or duplicate required checks")
    require(bool(checks) and (r["quality_status"] != "passed" or set(checks.values()) == {"passed"})
            and (r["quality_status"] != "failed" or "failed" in checks.values()),
            "evidence", "Quality checks disagree with report")
    reasons = {v["field"] for v in e["reasons"]}
    for k in ("quality_status", "convergence_status", "validation_status", "eligible_for_ranking"):
        if r[k] in ("not_evaluated", "not_applicable", False):
            require(k in reasons, "evidence", f"Missing reason for {k}")
    params = read(local("resolved_input.json"))
    validate_shape(params, schema("parameters", "run"), "/parameters")
    validate_shape(docs["request"]["parameters"], schema("parameters", "run"), "/parameters")
    require(m["dependencies"] == read(local("inputs.json"))["dependencies"], "inputs", "Dependency list mismatch")
    return r, m, params
