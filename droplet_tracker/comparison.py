"""Saved-event analyses. No file in the source OpenFOAM case is needed."""
import math
import sqlite3
from bisect import bisect_right
from contextlib import closing
from pathlib import Path

from . import history, quality
from .contracts import loads, read
from .droplet_results import DEPOSITS, PARTICLES, read_result
from .quality import POINT, RECORD, _data, require


def _open(path):
    return closing(sqlite3.connect(Path(path).resolve().as_uri()+"?mode=ro", uri=True))


def flow_rates(path, interval_s):
    """Group and stream rates, [left, right), including the final endpoint in the last bin."""
    if type(interval_s) not in (int, float) or not math.isfinite(interval_s) or interval_s <= 0:
        raise ValueError("Expected a positive finite interval in seconds")
    s = loads(read_result(Path(path), "summary"))
    start, end = s["start"], s["end"]
    size = (end-start)/interval_s
    if not math.isfinite(size) or size*len(s["groups"])*(1+len(s["outlets"])) > 1_000_000:
        raise ValueError("Use a wider interval (maximum 1000000 stream bins)")
    edges = [start+i*interval_s for i in range(max(1, math.ceil(size)))]
    if len(edges) > 1 and edges[-1] >= math.nextafter(end, start):
        edges.pop()
    edges.append(end)
    widths = [b-a for a, b in zip(edges, edges[1:])]
    if min(widths) <= 0:
        raise ValueError("Interval below time precision")
    audit = quality.audit(path, deep=False)
    groups = []
    with _open(path) as db:
        for i, group in enumerate(s["groups"]):
            streams = {"injected": [0]*len(widths)}
            streams.update({"outlet:"+name: [0]*len(widths) for name in s["outlets"]})
            events = _data(db, i, PARTICLES, group["count"]*RECORD.size)
            for t, at, fate, _ in RECORD.iter_unpack(events):
                streams["injected"][bisect_right(edges, t)-1] += 1
                if 5 <= fate < 5+len(s["outlets"]):
                    key = "outlet:"+s["outlets"][fate-5]
                    streams[key][min(bisect_right(edges, at)-1, len(widths)-1)] += 1
            rates = {}
            for name, counts in streams.items():
                values = quality.amounts(group, counts)
                totals = audit["groups"][i]["final"][name]
                rates[name] = {}
                for k in ("tracked", "drops", "kg"):
                    series = [v[k]/w for v, w in zip(values, widths)]
                    integral = math.fsum(r*w for r, w in zip(series, widths))
                    require(math.isfinite(integral) and math.isclose(integral, totals[k], rel_tol=1e-12),
                            "flow", f"Group {i}, {name}, {k}")
                    rates[name][k+"_per_s"] = series
            groups.append(dict(group=i, source_id=audit["groups"][i]["source_id"],
                               diameter_um=group["diameter_um"], streams=rates))
    return dict(edges_s=edges, groups=groups, outside=audit["outside"])


def _deposits(db, i, group):
    data = _data(db, i, DEPOSITS, group["inventory"][-1][2]*POINT.size)
    return {int(pid): (x, y, z) for x, y, z, _, _, pid, _ in POINT.iter_unpack(data)}


def _paired(db_a, db_b, i, a, b, labels):
    n = a["count"]
    require(n == b["count"] and a["diameter_um"] == b["diameter_um"] and a["mass_kg"] == b["mass_kg"],
            "pair", "Group mismatch")
    records = [RECORD.iter_unpack(_data(db, i, PARTICLES, n*RECORD.size)) for db in (db_a, db_b)]
    changed, pairs = 0, 0
    times = None
    for first, second in zip(*records):
        require(first[0] == second[0], "pair", "Different injection times")
        if first[2:] != second[2:]:
            changed += 1
        elif first[2] != 1:
            pairs += 1
            times = max(times or 0., abs(first[1]-second[1]))
    left, right = _deposits(db_a, i, a), _deposits(db_b, i, b)
    both = left.keys() & right.keys()
    delta = [y-x for x, y in zip(a["inventory"][-1], b["inventory"][-1])]
    rates = {label: 100*d/n if n else None for label, d in zip(labels, delta)
             if label.startswith("outlet:") or label == "deposited"}
    return dict(group=i, common_ids=n, missing_ids=0, changed_terminal_ids=changed,
                common_events=pairs, max_event_delta_s=times, common_deposits=len(both),
                max_contact_delta_m=max((math.dist(left[k], right[k]) for k in both), default=None),
                active_delta_kg=delta[1]*a["mass_kg"], fraction_delta_pp=rates,
                max_fraction_delta_pp=max(map(abs, rates.values())) if n else None)


def compare_steps(coarse, fine, *, limits=None):
    """Compare matched h and h/2 runs. Caller-defined absolute limits apply per nonempty group."""
    allowed = {"max_fraction_delta_pp", "active_delta_kg", "changed_terminal_ids",
               "max_event_delta_s", "max_contact_delta_m"}
    limits = {} if limits is None else limits
    if not isinstance(limits, dict) or not set(limits) <= allowed or any(
            type(v) not in (int, float) or not math.isfinite(v) or v < 0 for v in limits.values()):
        raise ValueError("Unknown measure or invalid absolute tolerance")
    inputs, summaries, seeds, runs, steps = [], [], [], [], []
    paths = []
    for folder in (Path(coarse), Path(fine)):
        report, manifest, p = history.bundle(folder)
        require(report["exit_code"] == 0, "pair", "Both inventories must pass")
        steps.append(p["time"].pop("dt_s"))
        inputs.append((manifest["dependencies"], manifest["tool_version"], manifest["environment"], p))
        runs.append(report["run_id"])
        integration = read(folder/"diagnostics.json")["integration"]
        seeds.append([item["seed_positions_sha256"] for item in integration])
        paths.append(folder/"result.drops")
        quality.audit(paths[-1])
        summaries.append(loads(read_result(paths[-1], "summary")))
    a, b = summaries
    require(inputs[0] == inputs[1] and math.isclose(steps[0], 2*steps[1], rel_tol=1e-12)
            and seeds[0] == seeds[1] and len(seeds[0]) == len(a["groups"]) == len(b["groups"])
            and all(value or not g["count"] for value, g in zip(seeds[0], a["groups"]))
            and a["patches"] == b["patches"], "pair", "Expected identical releases, inputs and h vs h/2")
    with _open(paths[0]) as left, _open(paths[1]) as right:
        groups = [_paired(left, right, i, x, y, quality.columns(a))
                  for i, (x, y) in enumerate(zip(a["groups"], b["groups"]))]
    missing, failed = [], []
    for g in groups:
        if g["common_ids"]:
            for key, bound in limits.items():
                if g[key] is None:
                    missing.append([g["group"], key])
                elif abs(g[key]) > bound:
                    failed.append([g["group"], key])
    status = "failed" if failed else "not_evaluated" if missing or not limits else "passed"
    return dict(run_ids=runs, dt_s=steps, groups=groups, limits=limits, missing=missing, failed=failed,
                quality_status=status, validation_status="not_evaluated", eligible_for_ranking=False)
