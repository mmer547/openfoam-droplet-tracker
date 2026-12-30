"""Offline inventory-v1 audits. This module must not import a tracking engine."""
import csv
import io
import math
import sqlite3
import struct
import zlib
from bisect import bisect_left, bisect_right
from contextlib import closing
from pathlib import Path

from .contracts import loads
from .droplet_results import DEPOSITS, PARTICLES, injection_groups, read_result

PROFILE = "inventory-v1"
CRITERIA = [PROFILE, "tracked residual = 0", "outside = 0", "time coverage = complete",
            "weighted rtol=1e-12, atol=1e-12 drops or min(1e-18 kg, 1e-6 * particle mass)"]
RECORD = struct.Struct("<ddii")
POINT = struct.Struct("<7d")


class Violation(ValueError):
    def __init__(self, code, detail):
        super().__init__(detail)
        self.code = "quality."+code


def require(ok, code, detail):
    if not ok:
        raise Violation(code, detail)


def columns(summary):
    labels = ["injected", "active", "deposited", "boundary", "outside"]
    labels.extend("outlet:"+patch for patch in summary["outlets"])
    if summary.get("version", 1) >= 2:
        labels.append("inlet_escape")
    return labels


def amounts(group, row):
    return [dict(tracked=n, drops=n*group["weight"], kg=n*group["mass_kg"]) for n in row]


def balances(summary, frame=-1, group=-1):
    """Aggregate after weighting, never across particle IDs or raw percentages."""
    groups = summary["groups"] if group == -1 else [summary["groups"][group]]
    rows = [amounts(g, g["inventory"][frame]) for g in groups]
    return {label: dict(tracked=sum(v["tracked"] for v in values),
                        drops=math.fsum(v["drops"] for v in values), kg=math.fsum(v["kg"] for v in values))
            for label, values in zip(columns(summary), zip(*rows))}


def inventory_csv(summary):
    """Preserve the original GUI CSV column names and frame-major order."""
    stream = io.StringIO(newline="")
    names = ["airborne" if key == "active" else key for key in columns(summary)]
    header = ["time_s", "diameter_um", "drops_per_particle", "kg_per_particle"]
    header.extend(name+"_"+field for name in names for field in ("tracked", "drops", "kg"))
    if "sources" in summary:
        header.append("source")
    csv.writer(stream, quoting=csv.QUOTE_ALL).writerow(header)
    writer = csv.writer(stream)
    for frame, t in enumerate(summary["times"]):
        for g in summary["groups"]:
            row = [t, g["diameter_um"], g["weight"], g["mass_kg"]]
            for values in amounts(g, g["inventory"][frame]):
                row.extend((values["tracked"], values["drops"], values["kg"]))
            if "sources" in summary:
                row.append(g["source"])
            writer.writerow(row)
    return stream.getvalue().encode("utf-8-sig")


def _data(db, index, frame, size):
    row = db.execute("SELECT data FROM points WHERE g=? AND frame=?", (index, frame)).fetchone()
    if not row and not size:
        return b""
    require(row is not None, "missing", f"Group {index}, frame {frame}: missing particle data")
    decoder = zlib.decompressobj()
    data = decoder.decompress(row[0], size+1)
    require(decoder.eof and not decoder.unused_data and len(data) == size,
            "length", f"Group {index}, frame {frame}: invalid record length")
    return data


def _positions(db, index, frame, n, records, times):
    seen = set()
    for x, y, z, born, g, pid, at in POINT.iter_unpack(_data(db, index, frame, n*POINT.size)):
        require(g == index and pid.is_integer() and 0 <= pid < len(records)//RECORD.size and pid not in seen
                and all(map(math.isfinite, (x, y, z, born))), "position", f"Invalid point {index}/{frame}/{pid}")
        seen.add(pid)
        birth, end, fate, _ = RECORD.unpack_from(records, int(pid)*RECORD.size)
        valid = (fate == 2 and at == end if frame == DEPOSITS else
                 math.isnan(at) and birth < times[frame] and (fate == 1 or end > times[frame]))
        require(born == birth and valid, "position", f"Inconsistent position {index}/{frame}/{pid}")


def _events(db, s, group, index, width, deep):
    times, outlets = s["times"], s["outlets"]
    records = _data(db, index, PARTICLES, group["count"]*RECORD.size)
    delta = [[0]*width for _ in times]
    walls = {}
    for pid, (birth, end, fate, patch) in enumerate(RECORD.iter_unpack(records)):
        detail = f"Group {index}, particle {pid}"
        require(s["start"] <= birth <= end <= s["end"] and birth < s["end"], "time", detail)
        require(1 <= fate < width and -1 <= patch < len(s["patches"]), "state", detail)
        name = s["patches"][patch] if patch >= 0 else None
        if fate in (1, 4):
            require(name is None and (fate != 1 or end == s["end"]), "state", detail)
        elif fate == 2:
            require(name in s["walls"] and s["wall"] == "stick", "wall", detail)
            walls[name] = walls.get(name, 0)+1
        elif fate == 3:
            require(name and name not in outlets and name not in s["walls"] and
                    (s.get("version", 1) < 2 or name != s.get("inlet")), "boundary", detail)
        elif fate < 5+len(outlets):
            require(name == outlets[fate-5], "outlet", detail)
        else:
            require(name and name == s.get("inlet") and s.get("inlet_interaction") != "rebound",
                    "inlet", detail)
        # Releases exactly on a saved time belong to the next step. End events
        # at that time belong to the completed step, except at immediate release.
        first = bisect_right(times, birth)
        delta[first][0] += 1
        delta[first][1] += 1
        if fate != 1:
            last = max(first, bisect_left(times, end))
            delta[last][1] -= 1
            delta[last][fate] += 1
    counts = [0]*width
    for frame, change in enumerate(delta):
        counts = [a+b for a, b in zip(counts, change)]
        require(counts == group["inventory"][frame], "events", f"Group {index}, frame {frame}")
        if deep:
            _positions(db, index, frame, counts[1], records, times)
    if deep:
        _positions(db, index, DEPOSITS, counts[2], records, times)
    return {key: amounts(group, [n])[0] for key, n in walls.items()}


def _group(db, s, i, planned, labels, deep):
    g = s["groups"][i]
    detail = f"Group {i}"
    for key in ("source", "count", "diameter_um"):
        require(g.get(key) == planned.get(key), "plan", f"{detail}: {key}")
    source = s["sources"][g["source"]] if "sources" in s else s
    diameter = g["diameter_um"]
    one = s["rho"]*math.pi/6*(diameter/1e6)**3
    mass, weight = g["mass_kg"], g["weight"]
    atol = min(1e-18, planned["mass_kg"]*1e-6)
    require(mass > 0 and weight > 0 and math.isclose(mass, planned["mass_kg"], rel_tol=1e-12, abs_tol=atol)
            and math.isclose(weight*one, mass, rel_tol=1e-12, abs_tol=atol), "weight", detail)
    target = g["count"]*one
    if source["mode"] != "count":
        rows = source["rows"]
        share = next(r["percent"] for r in rows if r["diameter"] == diameter)
        target = source["amount"]*.001*share/math.fsum(r["percent"] for r in rows)
        if source["mode"] == "rate":
            target *= s["duration"]
    diff = mass*g["count"]-target
    limit = one*(.5+min(4*math.ulp(target/one), 1e-10)) if source.get("track_all") else 0
    require(abs(diff) <= limit+max(atol, 1e-12*target), "target", detail)
    require(len(g["inventory"]) == len(s["times"]), "frames", detail)
    errors = dict(tracked=0, drops=0., kg=0.)
    for frame, row in enumerate(g["inventory"]):
        require(len(row) == len(labels) and all(type(n) is int and n >= 0 for n in row)
                and sum(row[1:]) == row[0], "balance", f"{detail}, frame {frame}")
        for key, factor, abs_tol in (("drops", weight, 1e-12), ("kg", mass, atol)):
            left = row[0]*factor
            right = math.fsum(n*factor for n in row[1:])
            require(math.isclose(left, right, rel_tol=1e-12, abs_tol=abs_tol), "balance", detail)
            errors[key] = max(errors[key], abs(left-right))
    require(g["inventory"][-1][0] == g["count"], "incomplete", detail)
    walls = _events(db, s, g, i, len(labels), deep)
    return dict(group=i, source=g.get("source", 0), source_id=source.get("id", "s1" if "sources" not in s else None),
                diameter_um=diameter, target_kg=target, rounding_delta_kg=diff, max_abs_residual=errors,
                wall_deposits=walls, final=dict(zip(labels, amounts(g, g["inventory"][-1]))),
                midpoint_fallbacks=g.get("midpoint_fallbacks"))


def audit(path, *, deep=True, poll=lambda: None):
    """Check one group at a time. Never open the case recorded in metadata."""
    path = Path(path)
    s = loads(read_result(path, "summary"))
    require(s.get("version", 1) in (1, 2, 3), "version", "Unknown .drops version")
    times = s["times"]
    require(times and times[0] > s["start"] and all(a < b for a, b in zip(times, times[1:]))
            and times[-1] == s["end"], "coverage", "Invalid saved time range")
    require(s["outlets"] and len(set(s["outlets"])) == len(s["outlets"])
            and set(s["outlets"]).issubset(s["patches"]) and s.get("inlet") not in s["outlets"]
            and not set(s["outlets"]).intersection(s["walls"]) and len(set(s["patches"])) == len(s["patches"]),
            "outlets", "Invalid outlet list")
    planned = injection_groups(s)
    require(planned and len(planned) == len(s["groups"]), "plan", "Group count mismatch")
    labels = columns(s)
    with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)) as db:
        if deep:
            require(db.execute("PRAGMA quick_check").fetchone() == ("ok",), "sqlite", "Invalid database")
            extra = db.execute("SELECT 1 FROM points WHERE g NOT BETWEEN 0 AND ? OR frame NOT BETWEEN ? AND ? "
                               "OR typeof(g) != 'integer' OR typeof(frame) != 'integer' LIMIT 1",
                               (len(planned)-1, PARTICLES, len(times)-1)).fetchone()
            require(not extra, "frames", "Unexpected group or saved frame")
            loads(read_result(path, "geometry"))
        groups = []
        for i, plan in enumerate(planned):
            poll()
            groups.append(_group(db, s, i, plan, labels, deep))
    totals = balances(s)
    return dict(profile=PROFILE, end_s=s["end"], frames=len(times), groups=groups, totals=totals,
                positions_checked=deep, outside=totals["outside"]["tracked"],
                time_step_comparison="not_evaluated", upstream_convergence="not_evaluated")


def metrics(quality):
    result = {}
    for i, (label, data) in enumerate(quality["totals"].items()):
        key = "outlet_"+str(i-5) if label.startswith("outlet:") else label
        for field, unit in (("tracked", "1"), ("drops", "1"), ("kg", "kg")):
            result[key+"_"+field] = dict(value=data[field], unit=unit,
                                         definition=f"{label} {field}, all groups at {quality['end_s']} s")
    return result
