"""Check gravity separation in the app's unit cube with a prescribed uniform gas flow."""
import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/"tests")]

from droplet_app import Jobs
from droplet_results import read_result
from test_droplet_results import make_case, points


DIAMETERS = (50, 100, 150, 200, 250, 300)
COUNT = 10_000
RHO, GAS, MU = 998.2, 1.204, 1.81e-5
G = 9.81
STEPS = (.005, .0025)


def cases(folder):
    for dt in STEPS:
        for g in (0., G):
            name = "gravity-" + ("on" if g else "off") + ("-half" if dt == STEPS[1] else "")
            yield folder/(name+".drops"), dict(
                case=str(folder/"gravity/box.foam"), inlet="inlet", outlets=["outletA", "outletB"],
                wall="stick", inlet_interaction="escape", engine="vtk", workers=2,
                mode="count", rows=[dict(diameter=d, count=COUNT) for d in DIAMETERS],
                rho=RHO, gas=GAS, mu=MU, velocity=None, gravity=[0., 0., -g], seed=42,
                start=0., duration=0., end=1.05, dt=dt, interval=.05)


def run_cases(folder):
    for path in [folder/"gravity", *(p for p, _ in cases(folder))]:
        if path.exists():
            raise FileExistsError(f"{path} exists. Use a new --output-dir or --verify-only.")
    make_case(folder/"gravity")
    # Run independent app workers. Each uses the two cells for parallel sampling.
    running = {}
    for path, config in cases(folder):
        job = Jobs(folder)
        running[path] = job, folder/job.start(config)["name"]
    while running:
        for path, (job, temp) in list(running.items()):
            with job.lock:
                status = job.status.copy()
            if status["state"] == "done":
                temp.rename(path)
                print(path.name, round(status["elapsed"], 1), "s")
                del running[path]
            elif status["state"] in ("failed", "cancelled"):
                raise RuntimeError(f"{path.name}: {status}")
        if running:
            time.sleep(.5)


def reference(d, steps=20_000):
    """Independent RK4 solution of the vertical force balance, downward positive (SI)."""
    volume, area = math.pi*d**3/6, math.pi*d**2/4
    weight = (RHO-GAS)*G*volume

    def acceleration(w):
        if w == 0:
            return weight/(RHO*volume)
        re = GAS*d*w/MU
        cd = 24/re*(1+re**(2/3)/6) if re <= 1000 else .424
        return (weight - .5*GAS*area*cd*w*w)/(RHO*volume)

    # Solve the stationary force balance separately from the transient calculation.
    lo, hi = 0., 10.  # m/s, above the terminal velocity of the largest drop
    for _ in range(60):
        mid = (lo+hi)/2
        if acceleration(mid) > 0:
            lo = mid
        else:
            hi = mid

    h = 1/steps  # one second from inlet to outlet
    distance = np.zeros(steps+1)
    w = 0.
    for i in range(steps):
        a = acceleration(w)
        b = acceleration(w+h*a/2)
        c = acceleration(w+h*b/2)
        e = acceleration(w+h*c)
        distance[i+1] = distance[i] + h*(w+h*(a+b+c)/6)
        w += h*(a+2*b+2*c+e)/6
    return distance, (lo+hi)/2


def verify_group(path, index, group, records, inlet, fall):
    um = DIAMETERS[index]
    radius = um*5e-7
    mass = RHO*4*math.pi*radius**3/3
    inv = np.array(group["inventory"])
    np.testing.assert_equal([group["diameter_um"], group["count"], group["weight"]], [um, COUNT, 1])
    np.testing.assert_allclose(group["mass_kg"], mass, rtol=1e-12, atol=0)
    np.testing.assert_equal(inv[:, 0], COUNT)
    np.testing.assert_equal(inv[:, 1:].sum(axis=1), inv[:, 0])
    np.testing.assert_equal(inv[:, [3, 4, 7]], 0)

    # The transverse coordinates of the zero-gravity run are the injection coordinates.
    y, z = inlet.T
    captured = np.zeros(COUNT, dtype=bool)
    last = np.full(COUNT, np.nan)
    for row in records:
        pid = int(row["id"])
        if not (0 <= pid < COUNT and np.isnan(last[pid]) and float(row["injection_s"]) == 0):
            raise ValueError(f"Invalid particle record: {row}")
        last[pid] = float(row["last_s"])
        captured[pid] = row["status"] == "deposited"
        expected = ("deposited", "walls") if captured[pid] else (
            "escaped", "outletA" if y[pid] < .5 else "outletB")
        if (row["status"], row["patch"]) != expected:
            raise ValueError(f"Unexpected fate: {row}")
    if not (np.isfinite(last).all() and (last >= 0).all() and (last <= 1+1e-10).all()):
        raise ValueError("Missing particle or invalid residence time")
    np.testing.assert_allclose(last[~captured], 1., rtol=0, atol=1e-10)
    floor = int(captured.sum())
    a = int((~captured & (y < .5)).sum())
    b = COUNT-floor-a
    np.testing.assert_equal(inv[-1], [COUNT, 0, floor, 0, 0, a, b, 0])
    np.testing.assert_allclose((floor+a+b)*group["mass_kg"], COUNT*mass, rtol=1e-12, atol=0)

    # No other wall may contribute to gravity separation. Check all deposit locations.
    deposits = points(path, len(inv)-1, index)
    ids = deposits[:, 5].astype(int)
    np.testing.assert_equal(np.sort(ids), np.flatnonzero(captured))
    np.testing.assert_allclose(deposits[:, 2], radius, rtol=0, atol=1e-10)
    np.testing.assert_allclose(deposits[:, 1], y[ids], rtol=0, atol=1e-10)
    np.testing.assert_allclose(deposits[:, 0], last[ids], rtol=0, atol=1e-10)  # Ux = 1 m/s
    np.testing.assert_allclose(deposits[:, 6], last[ids], rtol=0, atol=1e-10)
    # Check displacement before the outlet, even for diameters with 100% capture.
    half = points(path, 9, index)  # tenth frame at t = 0.5 s
    live = half[np.isnan(half[:, 6])]
    live_ids = live[:, 5].astype(int)
    np.testing.assert_equal(np.sort(half[:, 5]), np.arange(COUNT))
    np.testing.assert_equal(len(live), inv[9, 1])
    np.testing.assert_allclose(live[:, 0], .5, rtol=0, atol=1e-10)
    np.testing.assert_allclose(live[:, 1], y[live_ids], rtol=0, atol=1e-10)
    displacement = z[live_ids]-live[:, 2]
    error = np.max(np.abs(displacement-fall[len(fall)//2]))
    if not error <= .001:
        raise ValueError(f"{path.name} {um} um: displacement error {error} m")
    prediction = z-radius <= fall[-1]
    mismatches = int(np.count_nonzero(prediction != captured))
    if (fall[-1] == 0 and floor) or mismatches > .01*COUNT:
        raise ValueError(f"{path.name} {um} um: {mismatches} fates differ from RK4")
    return dict(diameter_um=um, injected=COUNT, floor=floor, outletA=a, outletB=b,
                floor_pct=100*floor/COUNT, reference_count=int(prediction.sum()),
                differing_ids=mismatches, uniform_pct=100*min(1., fall[-1]/(1-2*radius)),
                half_s_floor=int(inv[9, 2]), half_s_drop_m=float(np.mean(displacement)),
                half_s_max_error_m=error, injected_kg=COUNT*mass, floor_kg=floor*mass,
                escaped_kg=(a+b)*mass)


def verify(folder):
    refs = {}
    for um in DIAMETERS:
        d = um*1e-6
        fall, terminal = reference(d)
        finer, _ = reference(d, 40_000)
        np.testing.assert_allclose(fall, finer[::2], rtol=0, atol=1e-9)
        refs[um] = fall, terminal

    inlets, baseline, results = {}, {}, []
    for path, config in cases(folder):
        summary = json.loads(read_result(path, "summary"))
        for key, value in config.items():
            if key != "case" and summary[key] != value:
                raise ValueError(f"{path.name}: unexpected {key}")
        np.testing.assert_equal(summary["flow_times"], [0.])
        np.testing.assert_equal(summary["contact_model"], "radius-slide")
        np.testing.assert_allclose(summary["times"], np.arange(1, 22)*.05)
        np.testing.assert_equal(len(summary["groups"]), len(DIAMETERS))
        records = {um: [] for um in DIAMETERS}
        raw = read_result(path, "particles").decode("utf-8-sig")
        for row in csv.DictReader(raw.splitlines()):
            records[int(row["diameter_um"])].append(row)
        g = abs(config["gravity"][2])
        dt = config["dt"]
        for i, group in enumerate(summary["groups"]):
            um = DIAMETERS[i]
            if not g:
                first = points(path, 0, i)
                np.testing.assert_equal(first[:, 5], np.arange(COUNT))
                inlet = first[:, 1:3]
                np.testing.assert_equal(inlets.setdefault(um, inlet), inlet)
            fall, terminal = refs[um]
            if not g:
                fall, terminal = np.zeros_like(fall), 0.
            result = verify_group(path, i, group, records[um], inlets[um], fall)
            change = round((result["floor"]-baseline.setdefault((g, um), result["floor"]))*100/COUNT, 6)
            if abs(change) > 1.:
                raise ValueError(f"{path.name} {um} um: step halving changed capture by {change} pp")
            results.append(dict(file=path.name, gravity_z_m_s2=-g, dt_s=dt, **result,
                                change_pp=change, reference_fall_m=fall[-1], terminal_m_s=terminal))
            print(path.name, um, "um: floor, RK4, changed IDs, delta [pp]",
                  result["floor"], result["reference_count"], result["differing_ids"], round(change, 4))
    return results


def write_summary(folder, results):
    with (folder/"gravity/summary.csv").open("x", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"droplet-results")
    parser.add_argument("--verify-only", action="store_true", help="check existing results without writing")
    args = parser.parse_args()
    folder = args.output_dir.resolve()
    if not args.verify_only:
        run_cases(folder)
    results = verify(folder)
    if not args.verify_only:
        write_summary(folder, results)
    print("PASS", folder)


if __name__ == "__main__":
    main()
