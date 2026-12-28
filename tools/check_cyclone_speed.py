"""Track droplets with the app on the three cases from validation/cyclone-speed/Allrun."""
import argparse
import csv
import json
import os
import sys
import tempfile
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from droplet_results import calculate, read_result
from track_particles import Flow, run

SPEEDS = (5, 10, 20)
SIZES = (5, 20, 50, 100)
COUNT = 300


def ring(folder, speed):
    """Compare against zero-inertia tracers away from the inlet and walls."""
    marker = folder / f"U{speed}/cyclone.foam"
    dest = folder / f"ring-U{speed}"
    dest.mkdir()
    angle = np.arange(72)*np.pi/36
    x, y = np.cos(angle), np.sin(angle)
    xyz = np.column_stack((.35*x, .35*y, np.full_like(x, .3)))
    seeds = dest / "seeds.csv"
    np.savetxt(seeds, xyz, header="x,y,z", comments="", delimiter=",")
    with closing(Flow(marker, 31000)) as flow:
        patches = flow.boundary_surfaces()
        gas, valid = flow.sample(0, xyz)
        if not valid.all():
            raise ValueError("Ring outside mesh")
        tangential = gas[:, 1]*x - gas[:, 0]*y
        np.savetxt(dest/"gas.csv", np.column_stack((xyz, gas, tangential)),
                   header="x,y,z,ux,uy,uz,utheta", comments="", delimiter=",")
        end = .5/speed
        for steps in (500, 1000):
            for size in (0, *SIZES):
                path = dest / f"{steps}-{size}.csv"
                args = SimpleNamespace(case=marker, seeds=seeds, patch=None, outlet=["outlet"],
                                       wall=[], wall_interaction="stick", start=0., end=end,
                                       dt=end/steps, injection_duration=0., tau=0.,
                                       diameter=size*1e-6 if size else None, liquid_density=1000,
                                       gas_density=1.204, gas_viscosity=1.204*1.568e-5,
                                       gravity=[0, 0, 0], initial_velocity=None, output=path,
                                       flow_csv=None, track_interval=end*(1-.5/steps))
                run(args, flow=flow, patches=patches)


def ring_report(folder, speed):
    dest = folder / f"ring-U{speed}"
    seeds = np.loadtxt(dest/"seeds.csv", delimiter=",", skiprows=1)
    for steps in (500, 1000):
        for size in (0, *SIZES):
            path = dest / f"{steps}-{size}.csv"
            with path.open() as stream:
                rows = list(csv.DictReader(stream))
            if len(rows) != 2*len(seeds) or any(r["status"] != "active" for r in rows):
                raise ValueError(f"Unexpected boundary crossing in {path}")
            xyz = np.array([[float(r[k]) for k in "xyz"] for r in rows])
            np.testing.assert_allclose(xyz[:len(seeds)], seeds)
            last = rows[len(seeds):]
            np.testing.assert_equal([int(r["id"]) for r in last], np.arange(len(seeds)))
            np.testing.assert_allclose([float(r["time"]) for r in last], .5/speed)
            radius = np.linalg.norm(xyz[len(seeds):, :2], axis=1)
            if not size:
                tracer = radius
                continue
            delta = 1000*(radius-tracer)
            yield dict(speed_m_s=speed, steps=steps, diameter_um=size, count=len(seeds),
                       tracer_mean_mm=1000*tracer.mean(), drop_mean_mm=1000*radius.mean(),
                       mean_delta_mm=delta.mean(), outward_count=(delta > 0).sum())


def result(folder, speed, mode):
    name = f"{folder.name}-U{speed:02d}"
    if mode == "main":
        return folder.parent / (name + ".drops")
    return folder / f"{name}-{mode}.drops"


def track(folder, speed, mode):
    target = result(folder, speed, mode)
    if target.exists():
        raise FileExistsError(target)
    case = folder / f"U{speed}"
    marker = case / "cyclone.foam"
    if "solution converged" not in (case / "log.simpleFoam").read_text():
        raise ValueError(f"Check convergence in {case}")
    # Fix U*t and U*dt, so doubling the speed does not double the flight
    # distance or the displacement in a single integration step.
    step = .001 if mode == "fine" else .002
    config = dict(case=str(marker), inlet="inlet", outlets=["outlet"], wall="stick",
                  inlet_interaction="escape", engine="vtk", mode="count", amount=None,
                  seed=42, rho=1000, gas=1.204, mu=None, start=0., duration=0.,
                  end=4/speed, dt=step/speed, interval=.02/speed, velocity=None,
                  gravity=[0, 0, 0 if mode == "nog" else -9.81], workers=1,
                  cell_cache_size=31000,
                  rows=[dict(diameter=d, count=COUNT, percent=25) for d in SIZES])
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        tmp = Path(temp) / target.name
        summary = calculate(config, tmp)
        if (not summary["steady"] or summary["nu"] != 1.568e-5
                or len(summary["times"]) != 200 or summary["contact_model"] != "radius-slide"):
            raise ValueError(f"Unexpected tracking conditions in {case}")
        for group in summary["groups"]:
            counts = group["inventory"][-1]
            if counts[0] != COUNT or any(counts[3:5]) or sum(counts[1:]) != COUNT:
                raise ValueError(counts)
            print(target.name, group["diameter_um"], counts)
        read_result(tmp, "trails")
        tmp.rename(target)


def wall_report(folder, speed, mode, panels):
    path = result(folder, speed, mode)
    s = json.loads(read_result(path, "summary"))
    records = list(csv.DictReader(read_result(path, "particles").decode("utf-8-sig").splitlines()))
    for i, group in enumerate(s["groups"]):
        size = group["diameter_um"]
        n, live, stuck, other, lost, outlet, inlet = group["inventory"][-1]
        raw = read_result(path, "points", len(s["times"])-1, i)
        pts = np.frombuffer(raw, dtype="<f8").reshape(-1, 7)
        hit = np.isfinite(pts[:, 6])
        ids = {int(r["id"]) for r in records if float(r["diameter_um"]) == size
               and r["status"] == "deposited" and r["patch"] == "walls"}
        if (n != COUNT or len(pts) != stuck+live or n != len(pts)+inlet+outlet or other or lost
                or stuck != hit.sum() or ids != set(pts[hit, 5]) or len(np.unique(pts[:, 5])) != len(pts)):
            raise ValueError(f"Inconsistent inventory in {path}, {size} um")
        # Keep the cylindrical wall away from the duct, lid and cone junction.
        x, y, z = pts[:, :3].T
        r = np.hypot(x, y)
        side = hit & (r > .49) & (r < .505) & (z > .01) & (z < .99) & ((x <= 0) | (y <= 0))
        if mode == "main" and size == 50:
            panels.append((speed, pts, hit, side))
        yield dict(speed_m_s=speed, mode=mode, diameter_um=size, end_s=s["end"], dt_s=s["dt"],
                   injected=n, active=live, all_walls=stuck, side_sector=side.sum(),
                   side_percent=100*side.sum()/n, outlet=outlet, inlet=inlet, other=other, lost=lost)


def plot(folder, panels):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    os.environ.setdefault("MPLCONFIGDIR", str(folder/"mpl-cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    with closing(Flow(folder/"U10/cyclone.foam")) as flow:
        wall = flow.boundary_surfaces()["walls"]
    plane = vtk.vtkPlane()
    plane.SetOrigin(0, 0, .8)
    plane.SetNormal(0, 0, 1)
    cut = vtk.vtkCutter()
    cut.SetInputData(wall)
    cut.SetCutFunction(plane)
    cut.Update()
    section = cut.GetOutput()
    edges = vtk_to_numpy(section.GetLines().GetConnectivityArray()).reshape(-1, 2)
    lines = vtk_to_numpy(section.GetPoints().GetData())[edges, :2]
    plt.rcParams.update({"font.sans-serif": ["Meiryo", "Noto Sans CJK JP", "DejaVu Sans"],
                         "font.size": 11, "text.color": "#172D43", "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 3, figsize=(12, 5.4))
    fig.subplots_adjust(left=.06, right=.985, top=.78, bottom=.19, wspace=.16)
    fig.suptitle("サイクロン内の50 µm液滴の位置（XY投影、各300滴）", fontsize=16, y=.98)
    for ax, (speed, pts, hit, side) in zip(axes, panels, strict=True):
        ax.add_collection(LineCollection(lines, colors="#77889A", linewidths=1.05, zorder=0))
        for mask, color, marker, label in [(~hit, "#1768AC", "o", "浮遊"),
                                           (hit & ~side, "#58616B", "x", "その他の壁面付着"),
                                           (side, "#C34D09", "s", "円筒外壁の評価範囲に付着")]:
            ax.scatter(*pts[mask, :2].T, s=17, color=color, marker=marker, label=label,
                       alpha=.8, linewidths=1 if marker == "x" else 0)
        ax.set(xlim=(-.57, .6), ylim=(-.57, .57), aspect="equal",
               xticks=[-.5, 0, .5], yticks=[-.5, 0, .5], xlabel="x [m]")
        ax.set_title(f"{speed} m/s   {4/speed:g} s   ｜   {side.sum()} 滴（{side.mean():.0%}）", fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#B9C5D0")
        ax.tick_params(colors="#405468", labelsize=9)
    axes[0].set_ylabel("y [m]")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(.5, .915), ncol=3, frameon=False, markerscale=1.7)
    fig.text(.5, .04, "数値は入口側の第1象限を除く円筒外壁への初回到達数。輪郭は z = 0.8 m の断面。点は全高さを投影。", ha="center", fontsize=10)
    fig.savefig(folder/"cyclone-50um.png", dpi=150)
    plt.close(fig)


def report(folder):
    panels = []
    walls = [row for u in SPEEDS for mode in ("main", "nog", "fine")
             for row in wall_report(folder, u, mode, panels)]
    rings = [row for u in SPEEDS for row in ring_report(folder, u)]
    for name, rows in (("wall", walls), ("ring", rings)):
        with (folder/f"{name}.csv").open("w", newline="", encoding="utf-8-sig") as out:
            writer = csv.DictWriter(out, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
    plot(folder, panels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["main", "nog", "fine", "ring", "report"])
    parser.add_argument("speed", type=int, nargs="?", choices=SPEEDS)
    parser.add_argument("--folder", type=Path, default=ROOT/"droplet-results/cyclone-speed")
    args = parser.parse_args()
    if args.mode == "report":
        report(args.folder.resolve())
    elif not args.speed:
        parser.error("Specify inlet speed in m/s")
    elif args.mode == "ring":
        ring(args.folder.resolve(), args.speed)
    else:
        track(args.folder.resolve(), args.speed, args.mode)
