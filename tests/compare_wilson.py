"""Check the Wilson trajectory CSVs and compare matching input IDs, without reading a flow."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import NamedTuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from benchmark_wilson import METHODS, RADIUS, RHO, injection


class Tracks(NamedTuple):
    patch: np.ndarray
    time: np.ndarray
    xyz: np.ndarray


def read_tracks(stream, seeds):
    """Verify both halves of a run and align terminal records with the release order."""
    n = len(seeds)
    rows = list(csv.DictReader(stream))
    if len(rows) != 2*n:
        raise ValueError("Expected one release and one final record per ID")
    ids = np.array([int(row["id"]) for row in rows])
    if not np.array_equal(ids[:n], np.arange(n)) or not np.array_equal(np.sort(ids[n:]), ids[:n]):
        raise ValueError("Missing, reordered release or duplicate terminal ID")
    times = np.array([float(row["time"]) for row in rows])
    xyz = np.array([[float(row[k]) for k in "xyz"] for row in rows])
    if (not np.array_equal(xyz[:n], seeds) or not np.isfinite(xyz).all()
            or not np.isfinite(times).all() or np.any(times[:n] != 0)
            or any(row["status"] != "active" or row["patch"] for row in rows[:n])):
        raise ValueError("Inconsistent release or non-finite record")
    for i in range(n, 2*n):
        patch = rows[i]["patch"]
        status = rows[i]["status"]
        if not 0 < times[i] <= .3+1e-12:
            raise ValueError("Final time out of bounds")
        if patch == "section" and status == "escaped" and abs(xyz[i, 0]-RADIUS) < 1e-12:
            continue
        if patch in ("upstream", "bend") and status == "deposited":
            continue
        if not patch and status == "active" and abs(times[i]-.3) < 1e-12 and xyz[i, 0] < RADIUS:
            continue
        raise ValueError(f"Unexpected status or missed section at ID {ids[i]}: {patch}/{status}")
    order = n + np.argsort(ids[n:])
    return Tracks(np.array([rows[i]["patch"] for i in order]), times[order], xyz[order])


def inventory(tracks, diameter):
    n = len(tracks.patch)
    pre, bend, passed, active = (int(np.sum(tracks.patch == key))
                                 for key in ("upstream", "bend", "section", ""))
    mass = 770*RHO*math.pi*diameter**3/6
    counts = pre, bend, passed, active
    if sum(counts) != n or not math.isclose(math.fsum(c*mass for c in counts), n*mass, rel_tol=1e-14):
        raise ValueError("Count or mass balance failed")
    return dict(upstream=pre, bend=bend, passed=passed, active=active, mass_kg=n*mass,
                lo_pct=100*bend/(n-pre), hi_pct=100*(bend+active)/(n-pre))


def angles(tracks):
    return np.degrees(np.arctan2(-tracks.xyz[:, 2], RADIUS-tracks.xyz[:, 0]))


def step_index(times, step_us):
    # The 300 ms schedule accumulates roundoff. Treat events within
    # 1e-8 step of an endpoint as belonging to the step that just ended.
    return np.ceil(times/(step_us*1e-6) - 1e-8)


def compare(first, second, step_us=None):
    """Evaluate contact differences only for drops deposited in the bend in both runs."""
    a, b = first.patch == "bend", second.patch == "bend"
    common = a & b
    result = dict(lost=int(np.sum(a & ~b)), gained=int(np.sum(b & ~a)),
                  common=int(np.sum(common)), changed=int(np.sum(first.patch != second.patch)))
    if step_us is not None:
        shift = step_index(second.time, step_us)-step_index(first.time, step_us)
        result["earlier_step"] = int(np.sum(shift < 0))
        result["later_step"] = int(np.sum(shift > 0))
    if common.any():
        dt = (second.time[common]-first.time[common])*1e6
        dx = np.linalg.norm(second.xyz[common]-first.xyz[common], axis=1)*1e6
        da = angles(second)[common]-angles(first)[common]
        for name, values in (("dt_us", np.abs(dt)), ("dx_um", dx), ("angle_deg", np.abs(da))):
            result[name] = np.percentile(values, [50, 95, 100]).tolist()
        result["signed_dt_us"] = float(np.median(dt))
    return result


def summarize(case, output, st, steps, reference=None):
    seeds, ids, diameter = injection(case, st)
    previous = {}
    for step in steps:
        current = {}
        for method, (integrator, path) in METHODS.items():
            label = f"s{st}_h{step:g}_{method}"
            info = json.loads((output/(label+".json")).read_text(encoding="utf-8"))
            if (info["label"], info["integrator"], info["contact_path"], info["count"]) != (
                    label, integrator, path, len(ids)):
                raise ValueError(f"Inconsistent settings for {label}")
            with (output/(label+".csv")).open(newline="") as stream:
                tracks = current[method] = read_tracks(stream, seeds)
            result = dict(info, **inventory(tracks, diameter))
            if method == "A" and reference:
                name = f"refined_s{st}_radius_h{step:g}.csv"
                with (reference/name).open(newline="") as stream:
                    old = read_tracks(stream, seeds)
                result["archive_changed"] = int(np.sum(old.patch != tracks.patch))
                result["archive_max_dt_s"] = float(np.max(abs(old.time-tracks.time)))
                result["archive_max_dx_m"] = float(np.linalg.norm(old.xyz-tracks.xyz, axis=1).max())
            if method in previous:
                result["vs_coarser"] = compare(previous[method], tracks)
            yield result
        for pair in ("AB", "AC", "BD", "CD", "AD"):
            yield dict(label=f"s{st}_h{step:g}_{pair}",
                       **compare(current[pair[0]], current[pair[1]], step))
        previous = current


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="case containing tracks/seeds-2048.csv")
    parser.add_argument("output", type=Path, help="folder written by benchmark_wilson.py")
    parser.add_argument("--reference", type=Path, help="optional original analysis/tracks folder")
    args = parser.parse_args()
    for st, steps in ((11, [40, 20, 10, 5]), (26, [40, 20, 10, 5, 2.5])):
        for result in summarize(args.case, args.output, st, steps, args.reference):
            print(json.dumps(result, allow_nan=False))
