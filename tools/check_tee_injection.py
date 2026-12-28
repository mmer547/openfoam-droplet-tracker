"""Check the OpenFOAM tee run, track every drop and verify both outlet inventories."""
import argparse
import csv
import json
import math
import re
import struct
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from droplet_app import case_info
from droplet_results import calculate, read_result


def check_flow(case):
    mesh = (case/"log.checkMesh").read_text(errors="replace")
    if not re.search(r"cells:\s+8192\b", mesh) or "Mesh OK." not in mesh:
        raise ValueError("Expected 8192 cells and Mesh OK.")
    log = (case/"log.simpleFoam").read_text(errors="replace")
    steps = re.split(r"(?m)^Time = +(\d+)\s*$", log)
    if len(steps) < 3 or not re.search(r"(?m)^End\s*$", log):
        raise ValueError("simpleFoam has not finished")
    iteration = int(steps[-2])
    residuals = {k: float(v) for k, v in re.findall(
        r"Solving for (\w+), Initial residual = ([^,]+),", steps[-1])}
    if not all((case/str(iteration)/name).is_file() for name in ("U", "p")):
        raise ValueError("Final U or p field not found")

    def flux(name):
        path, = (case/"postProcessing"/name/"0").glob("*.dat")
        rows = [line.split() for line in path.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")]
        if float(rows[-1][0]) != iteration:
            raise ValueError(f"Missing final flux in {path}")
        return [float(row[1]) for row in rows[-20:]]

    histories = [flux(name) for name in ("Qin", "Qstraight", "Qside")]
    qi, qs, qb = [series[-1] for series in histories]
    imbalance = abs(qi+qs+qb)/abs(qi)
    variation = max(max(h)-min(h) for h in histories)/abs(qi)
    print("Iteration", iteration, "initial residuals", residuals)
    print("Inlet, straight, side [m3/s]", qi, qs, qb, "imbalance", imbalance,
          "flux range / inlet (last 20)", variation)
    if not (math.isclose(qi, -6e-5, rel_tol=1e-5) and min(qs, qb) > 0 and
            imbalance < .001 and variation < .001 and residuals["p"] < 1e-4 and
            max(residuals[k] for k in ("Ux", "Uy", "Uz")) < 1e-5):
        raise ValueError("Check velocity, pressure and flux convergence before tracking")
    return iteration


def verify(path, iteration):
    summary = json.loads(read_result(path, "summary"))
    if not summary["steady"] or summary["flow_times"] != [iteration]:
        raise ValueError("Wrong flow time selected")
    particles = read_result(path, "particles")
    records = list(csv.DictReader(particles.decode("utf-8-sig").splitlines()))
    last = {}
    for frame in range(len(summary["times"])):
        points = read_result(path, "points", frame)
        for x, y, z, birth, group, pid, deposit in struct.iter_unpack("<7d", points):
            last[group, pid] = (x, y)
    if len(records) != 859 or len(last) != 859:
        raise ValueError("Expected 859 distinct droplet trajectories")
    for index, group in enumerate(summary["groups"]):
        diameter = group["diameter_um"]
        mass = 1000 * 4/3 * math.pi * (diameter * 5e-7)**3
        expected = round(5e-8 / mass)
        rows = [r for r in records if float(r["diameter_um"]) == diameter]
        if (len(rows) != expected or {int(r["id"]) for r in rows} != set(range(expected))
                or group["weight"] != 1 or not math.isclose(group["mass_kg"], mass)):
            raise ValueError("Unexpected particle count, mass or ID")
        totals = Counter()
        for r in rows:
            pid = int(r["id"])
            if not math.isclose(float(r["injection_s"]), .5*pid/expected, abs_tol=1e-12):
                raise ValueError("Wrong release time")
            if r["status"] == "escaped":
                x, y = last[index, pid]
                # A trajectory close to one outlet cannot have crossed the other duct.
                patch = "outletStraight" if x > .19 else "outletSide" if y > .09 else None
                if r["patch"] != patch:
                    raise ValueError(f"Exit label disagrees with trajectory: {r}")
                totals[patch] += 1
            else:
                totals[r["status"]] += 1
        counts = [totals[name] for name in summary["outlets"]]
        for row in group["inventory"]:
            if sum(row[1:]) != row[0] or any(row[j] for j in (2, 3, 4, 7)):
                raise ValueError(f"Unexpected inventory: {row}")
        final = group["inventory"][-1]
        if not all(counts) or final != [expected, totals["active"], 0, 0, 0, *counts, 0]:
            raise ValueError(f"Outlet mismatch: {final} vs {totals}")
        print(diameter, "um: injected, straight, side, active [drops]", expected, *counts, final[1])
        print("Mass [mg]", *[n*mass*1e6 for n in (expected, *counts, final[1])])
    return particles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="?", type=Path, default=ROOT/"droplet-results/tee-v2606")
    args = parser.parse_args()
    case = args.case.resolve()
    iteration = check_flow(case)
    info = case_info(case/"tee.foam")
    outlets = [name for name, _ in info["patches"] if name.startswith("outlet")]
    if outlets != ["outletStraight", "outletSide"]:
        raise ValueError(f"Unexpected outlets: {outlets}")
    config = dict(case=info["case"], inlet="inlet", outlets=outlets, engine="vtk",
                  mode="mass", track_all=True, amount=.0001, rho=1000., gas=None, mu=None,
                  rows=[dict(diameter=d, percent=50) for d in (50, 100)],
                  wall="rebound", restitution=1., tangential_damping=0., inlet_interaction="escape",
                  gravity=[0., 0., 0.], velocity=None, seed=42, start=0., duration=.5,
                  end=6., dt=.0025, interval=.025)
    folder = ROOT/"droplet-results"
    result = folder/(case.name+".drops")
    if result.exists():
        raise FileExistsError(result)
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        path = Path(temp)/result.name
        calculate(config, path)
        data = verify(path, iteration)
        (case/"particles.csv").write_bytes(data)
        path.rename(result)
    print("PASS", result)


if __name__ == "__main__":
    main()
