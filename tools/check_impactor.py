"""Run the app's tracker for the plate example and split deposits by first patch."""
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


DIAMETERS = (10, 20, 50, 100, 200)
COUNT = 500
DESTINATIONS = ("plate", "floor", "walls", "outlet", "active")


def check_flow(case):
    mesh = (case/"log.checkMesh").read_text()
    if "Mesh OK." not in mesh or not re.search(r"cells:\s+34560\b", mesh):
        raise ValueError(f"Unexpected mesh in {case}")
    log = (case/"log.simpleFoam").read_text()
    last = re.split(r"(?m)^Time = +(\d+)\s*$", log)
    if len(last) < 3 or "solution converged" not in last[-1] or not last[-1].strip().endswith("End"):
        raise ValueError(f"No converged SIMPLE solution in {case}")
    iteration = int(last[-2])
    residuals = {key: float(value) for key, value in re.findall(
        r"Solving for (\w+), Initial residual = ([^,]+),", last[-1])}
    if not (residuals["p"] < 1e-6 and max(residuals[k] for k in ("Ux", "Uy", "Uz")) < 1e-7):
        raise ValueError(f"Final residuals {residuals}")

    def flux(patch):
        histories = (case/"postProcessing"/patch).glob("*/surfaceFieldValue.dat")
        path = max(histories, key=lambda p: float(p.parent.name))
        data = [line.split() for line in path.read_text().splitlines()
                if line.strip() and not line.lstrip().startswith("#")]
        if len(data) < 20 or float(data[-1][0]) != iteration:
            raise ValueError(f"Incomplete flow history in {path}")
        return [float(row[1]) for row in data[-20:]]

    inlet, outlet = flux("Qin"), flux("Qout")
    speed = round(-inlet[-1]/1e-4, 6)  # 10 mm x 10 mm
    error = abs(inlet[-1]+outlet[-1])/abs(inlet[-1])
    if (speed not in (.25, .5, 1.) or not error < 1e-5
            or not (max(outlet)-min(outlet))/abs(inlet[-1]) < 1e-5):
        raise ValueError(f"Check inlet and outlet flow in {case}")
    print(case.name, iteration, residuals, "Q [m3/s]", inlet[-1], outlet[-1], "imbalance", error)
    return speed, iteration


def settings(case, speed, gravity, dt):
    info = case_info(case/"impactor.foam")
    return dict(case=info["case"], inlet="inlet", outlets=["outlet"], engine="vtk",
                mode="count", amount=1., track_all=False, rho=1000., gas=None, mu=None,
                rows=[dict(diameter=d, count=COUNT, percent=20) for d in DIAMETERS],
                wall="stick", inlet_interaction="escape", gravity=[0., 0., gravity],
                velocity=[speed, 0., 0.], seed=42, start=0., duration=0., end=1.,
                dt=dt, interval=.0025, workers=1, cell_cache_size=8192)


def verify(path, config, iteration):
    s = json.loads(read_result(path, "summary"))
    if (not s["steady"] or s["flow_times"] != [iteration] or s["contact_model"] != "radius-slide"
            or s["walls"] != ["floor", "plate", "walls"]
            or any(s[k] != v for k, v in config.items() if k not in ("gas", "mu"))
            or not math.isclose(s["gas"], 1.2) or not math.isclose(s["mu"], 1.8e-5)):
        raise ValueError(f"Unexpected flow time, gas properties or settings in {path}")
    particles = list(csv.DictReader(read_result(path, "particles").decode("utf-8-sig").splitlines()))
    points = read_result(path, "points", len(s["times"])-1)
    positions = {(int(g), int(pid)): (x, y, z, at)
                 for x, y, z, _, g, pid, at in struct.iter_unpack("<7d", points)}
    rows = []
    for i, group in enumerate(s["groups"]):
        d = group["diameter_um"]
        records = [p for p in particles if float(p["diameter_um"]) == d]
        if len(records) != COUNT or {int(p["id"]) for p in records} != set(range(COUNT)):
            raise ValueError(f"Incorrect IDs at {d} um")
        counts = Counter()
        for p in records:
            status, patch = p["status"], p["patch"]
            if status == "deposited" and patch in s["walls"]:
                x, y, z, at = positions[i, int(p["id"])]
                r = d*5e-7
                if (at != float(p["last_s"]) or (patch == "floor" and abs(z-r) > 1e-8)
                        or (patch == "plate" and not (
                            .012-r-1e-8 <= x <= .014+r+1e-8 and z <= .016+r+1e-8
                            and min(abs(x-.012+r), abs(x-.014-r), abs(z-.016-r)) < 1e-8))):
                    raise ValueError(f"Inconsistent impact at {x}, {y}, {z}")
                counts[patch] += 1
            elif status == "escaped" and patch == "outlet":
                counts[patch] += 1
            elif status == "active":
                counts[status] += 1
            else:
                raise ValueError(f"Unclassified particle {p}")
        n = [counts[k] for k in DESTINATIONS]
        inventory = group["inventory"]
        if (inventory[-1] != [COUNT, n[4], sum(n[:3]), 0, 0, n[3], 0]
                or any(sum(t[1:]) != t[0] for t in inventory)
                or not math.isclose(group["mass_kg"], 1000*math.pi*(d*1e-6)**3/6)):
            raise ValueError(f"Inventory mismatch at {d} um")
        rows.append([path.name, s["velocity"][0], s["gravity"][2], s["dt"], d, COUNT,
                     *n, *(round(100*v/COUNT, 2) for v in n)])
        print(d, "um", dict(counts))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, nargs="+")
    parser.add_argument("--verify-only", action="store_true", help="Check existing .drops without rerunning")
    parser.add_argument("--half", action="store_true", help="Run only the half-step gravity check")
    parser.add_argument("--csv", type=Path, required=True, help="New summary file")
    args = parser.parse_args()
    if args.csv.exists():
        raise FileExistsError(args.csv)
    rows = []
    for case in args.cases:
        case = case.resolve()
        speed, iteration = check_flow(case)
        trials = [("-g-half", -9.81, .000125)] if args.half else [
            ("-g", -9.81, .00025), ("-nog", 0., .00025)]
        for suffix, gravity, dt in trials:
            config = settings(case, speed, gravity, dt)
            result = case.with_name(case.name+suffix+".drops")
            if args.verify_only:
                rows.extend(verify(result, config, iteration))
                continue
            if result.exists():
                raise FileExistsError(result)
            with tempfile.TemporaryDirectory(dir=case.parent) as tmp:
                staged = Path(tmp)/result.name
                calculate(config, staged)
                rows.extend(verify(staged, config, iteration))
                staged.rename(result)
    with args.csv.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["file", "inlet_m_s", "gravity_z_m_s2", "dt_s", "diameter_um", "injected",
                         *DESTINATIONS, *(name+"_pct" for name in DESTINATIONS)])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
