"""Compare point and finite-radius tracking on the saved v2606 cyclone."""
import argparse
import csv
import json
import math
import sqlite3
import sys
import tempfile
import zlib
from contextlib import closing
from pathlib import Path

import numpy as np
import vtk

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import track_particles as tr
from droplet_results import calculate, read_result

RESULTS = ROOT/"droplet-results"
MARKER = RESULTS/"cyclone/cyclone.foam"
DIAMETERS = (20, 100, 200, 1000, 10000)


def run_case(folder, diameter, model):
    path = folder/f"{diameter}-{model}.drops"
    if path.exists():
        raise FileExistsError(path)
    seed = 42 if diameter in (20, 200) else 43
    config = dict(case=str(MARKER), inlet="inlet", outlets=["outlet"], wall="rebound",
                  engine="vtk", mode="count", amount=None, seed=seed, rho=1000, gas=1.204,
                  mu=None, start=0, end=10, dt=.001, duration=.5, interval=.05,
                  velocity=None, gravity=[0, 0, -9.81], workers=1, cell_cache_size=31000,
                  rows=[dict(diameter=diameter, count=100, percent=100)],
                  restitution=1., tangential_damping=0., contact_model=model)
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        tmp = Path(temp)/path.name
        summary = calculate(config, tmp)
        if summary["flow_times"] != [3000.] or summary["nu"] != 1.568e-5:
            raise ValueError("Unexpected cyclone field or viscosity")
        tmp.rename(path)
    print(path, summary["groups"][0]["inventory"][-1])


def audit(path, locator):
    """Measure every stored centre against the original, unmodified wall."""
    s = json.loads(read_result(path, "summary"))
    group, = s["groups"]
    diameter = group["diameter_um"]
    frames = [np.frombuffer(read_result(path, "points", i), dtype="<f8").reshape(-1, 7)
              for i in range(len(s["times"]))]
    if len(frames) != 200 or not math.isclose(s["times"][-21], 9.):
        raise ValueError("Expected 50 ms frames ending at 10 s")
    for f, counts in zip(frames, group["inventory"], strict=True):
        if counts[0] != sum(counts[1:]) or len(f) != counts[1] or any(counts[2:5]):
            raise ValueError(f"Inventory mismatch or unclassified particles in {path}")
    rows = np.vstack(frames)
    closest = [0.]*3
    near, sub, d2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.)
    gap = np.empty(len(rows))
    for j, xyz in enumerate(rows[:, :3]):
        locator.FindClosestPoint(xyz, closest, near, sub, d2)
        gap[j] = math.sqrt(float(d2))*1e6
    under = gap < diameter/2 - 1e-5
    if s["contact_model"].startswith("radius") and under.any():
        raise ValueError(f"Sphere intersects the original wall in {path}")
    live = frames[-1]
    ids = live[:, 5]
    track = []
    for f in frames[-21:]:
        selected = f[np.searchsorted(f[:, 5], ids)]
        np.testing.assert_array_equal(selected[:, 5], ids)
        track.append(selected[:, :3])
    length = np.linalg.norm(np.diff(track, axis=0), axis=2).sum(axis=0)
    slow = length < 1e-6
    count, active, _, _, _, outlet, inlet = group["inventory"][-1]
    mass = 1000*math.pi/6*(diameter*1e-6)**3*1e6
    if not math.isclose(mass, group["mass_kg"]*1e6) or count != 100:
        raise ValueError("Unexpected mass or drop count")
    return dict(model=s["contact_model"], diameter_um=diameter, injected=count,
                outlet=outlet, inlet_return=inlet, active=active, slow=int(slow.sum()),
                bottom_100mm=int((live[:, 2] < -.9).sum()), slow_bottom=int((slow & (live[:, 2] < -.9)).sum()),
                saved_positions=len(rows), under_radius_points=int(under.sum()),
                under_radius_drops=len(np.unique(rows[under, 5])), min_distance_um=gap.min(),
                injected_mg=count*mass, outlet_mg=outlet*mass, inlet_return_mg=inlet*mass,
                active_mg=active*mass, slow_mg=slow.sum()*mass)


def combine(files, target):
    """Pack independently calculated diameter groups for simultaneous playback."""
    if target.exists():
        raise FileExistsError(target)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        tmp = Path(temp)/target.name
        tmp.write_bytes(files[0].read_bytes())
        s = json.loads(read_result(tmp, "summary"))
        s["group_seeds"] = [s["seed"]]
        s["group_contact_models"] = [s["contact_model"]]
        with closing(sqlite3.connect(tmp)) as db:
            for i, path in enumerate(files[1:], 1):
                incoming = json.loads(read_result(path, "summary"))
                for key in ("times", "patches", "outlets", "mu", "rho", "gas", "gravity", "dt", "flow_times"):
                    if s[key] != incoming[key]:
                        raise ValueError(f"Incompatible groups: {key}")
                if read_result(files[0], "geometry") != read_result(path, "geometry"):
                    raise ValueError("Inconsistent display geometry")
                s["groups"].extend(incoming["groups"])
                s["rows"].extend(incoming["rows"])
                s["group_seeds"].append(incoming["seed"])
                s["group_contact_models"].append(incoming["contact_model"])
                with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)) as src:
                    for frame, blob in src.execute("SELECT frame,data FROM points WHERE g=0"):
                        if frame >= 0:
                            data = np.frombuffer(zlib.decompress(blob), dtype="<f8").reshape(-1, 7).copy()
                            data[:, 4] = i
                            blob = zlib.compress(data.tobytes(), 1)
                        db.execute("INSERT INTO points VALUES (?,?,?)", (i, frame, blob))
            db.execute("UPDATE metadata SET value=? WHERE key='summary'",
                       (zlib.compress(json.dumps(s, allow_nan=False).encode()),))
            db.commit()
        particles = list(csv.DictReader(read_result(tmp, "particles").decode("utf-8-sig").splitlines()))
        expected = [r for path in files for r in
                    csv.DictReader(read_result(path, "particles").decode("utf-8-sig").splitlines())]
        if len(particles) != 100*len(files) or particles != expected:
            raise ValueError("Incomplete playback result")
        read_result(tmp, "trails")
        tmp.rename(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["point", "radius", "redraw", "radius-slide", "point-slide", "report"])
    parser.add_argument("diameter", nargs="?", type=int, choices=DIAMETERS)
    parser.add_argument("--folder", type=Path, default=RESULTS/"cyclone-wall-check")
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    if args.model != "report":
        if not args.diameter:
            parser.error("Specify the diameter in micrometres")
        return run_case(args.folder, args.diameter, args.model)
    flow = tr.Flow(MARKER)
    try:
        locator = vtk.vtkStaticCellLocator()
        locator.SetDataSet(flow.boundary_surfaces()["walls"])
        locator.BuildLocator()
        records, outputs = [], []
        for mode in ("point", "radius"):
            files = []
            for d in DIAMETERS:
                model = "radius-slide" if mode == "radius" and d in (100, 200) else mode
                path = args.folder/f"{d}-{model}.drops"
                row = audit(path, locator)
                print(row, flush=True)
                records.append(row)
                files.append(path)
            outputs.append((files, args.folder.parent/f"cyclone-wall-{mode}.drops"))
        for extra in ["10000-redraw.drops", "100-point-slide.drops"]:
            records.append(audit(args.folder/extra, locator))
        for files, target in outputs:
            combine(files, target)
        with (args.folder/"wall-balance.csv").open("x", encoding="utf-8-sig", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
    finally:
        flow.close()


if __name__ == "__main__":
    main()
