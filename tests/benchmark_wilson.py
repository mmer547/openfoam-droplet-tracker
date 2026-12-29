"""Factorial comparison on the Wilson Re=10000 standard mesh. See docs/wilson-method-comparison.md."""
import argparse
import json
import math
import sys
import time
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import vtk

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from droplet_tracker.finite_wall import inset_patches
from track_particles import Boundaries, CellPointFlow, run


METHODS = {"A": ("start", "chord"), "B": ("midpoint", "chord"),
           "C": ("start", "curve"), "D": ("midpoint", "curve")}
RHO = 1.18
NU = 1.56e-5
RE = 10000
RADIUS = .0381
WALLS = {"upstream", "bend", "downstream"}


def injection(case, st):
    xyz = np.loadtxt(case/"tracks/seeds-2048.csv", delimiter=",", skiprows=1)
    if xyz.shape != (2048, 3) or not np.isfinite(xyz).all():
        raise ValueError("Expected 2048 finite seed positions")
    d = .0103*math.sqrt(9*(st/100)/(770*RE))
    # Distance from the nearest edge of the 32-sided inlet.
    angles = (np.arange(32)+.5)*math.pi/16
    gap = .00515*math.cos(math.pi/32) - (xyz[:, :2] @ np.array([np.cos(angles), np.sin(angles)])).max(1)
    if np.flatnonzero(gap <= d/2).tolist() != [1142]:
        raise ValueError("Inlet exclusion differs from the reference case")
    ids = np.flatnonzero(gap > d/2)
    return xyz[ids], ids, d


def section():
    plane = vtk.vtkPlaneSource()
    plane.SetOutputPointsPrecision(vtk.vtkAlgorithm.DOUBLE_PRECISION)
    plane.SetOrigin(RADIUS, -.0065, -.0446)
    plane.SetPoint1(RADIUS, .0065, -.0446)
    plane.SetPoint2(RADIUS, -.0065, -.0316)
    triangles = vtk.vtkTriangleFilter()
    triangles.SetInputConnection(plane.GetOutputPort())
    triangles.Update()
    return triangles.GetOutput()


def contact_surfaces(flow, diameter):
    patches = inset_patches(flow.boundary_surfaces(), WALLS, diameter/2, faceted=True)
    patches["section"] = section()
    return patches, Boundaries(patches, WALLS, {"outlet", "section"}, "stick")


def benchmark(case, output, st, steps, methods):
    marker = case/"wilson.foam"
    xyz, ids, diameter = injection(case, st)
    output.mkdir(parents=True, exist_ok=True)
    with closing(CellPointFlow(marker)) as flow:
        if flow.times.tolist() != [230.] or len(flow.sampler.tets) != 92544*12:
            raise ValueError("Expected the 92544-cell mesh and frozen field at iteration 230")
        patches, boundary = contact_surfaces(flow, diameter)
        flow.sampler.values(0)
        for step in steps:
            for method in methods:
                label = f"s{st}_h{step:g}_{method}"
                path = output/(label+".csv")
                info = output/(label+".json")
                if path.exists() or info.exists():
                    raise FileExistsError(label)
                integrator, contact_path = METHODS[method]
                args = SimpleNamespace(
                    case=marker, patch=None, outlet=["outlet", "section"], wall=[],
                    wall_interaction="stick", start=0., end=.3, dt=step*1e-6, injection_duration=0.,
                    diameter=diameter, liquid_density=770*RHO, gas_density=RHO, gas_viscosity=RHO*NU,
                    gravity=[0., 0., -9.81], initial_velocity=[0., 0., -NU*RE/.0103], tau=0.,
                    parcel_tracking=False, drag_model="sphereDrag", output=path,
                    flow_csv=None, track_interval=1., integrator=integrator, contact_path=contact_path)
                start = time.perf_counter()
                cpu = time.process_time()
                fallback = run(args, flow=flow, patches=patches, boundaries=boundary, seeds=xyz)
                result = dict(label=label, seconds=time.perf_counter()-start,
                              cpu_seconds=time.process_time()-cpu, count=len(ids),
                              integrator=integrator, contact_path=contact_path, fallbacks=fallback)
                with info.open("x", encoding="utf-8") as stream:
                    json.dump(result, stream)
                print(result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--st", type=int, choices=(11, 26), required=True, help="100 times St")
    parser.add_argument("--steps", type=float, nargs="+", choices=(40, 20, 10, 5, 2.5),
                        default=[40, 20, 10, 5], help="step sizes in microseconds")
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    args = parser.parse_args()
    if args.output.resolve().is_relative_to(ROOT):
        parser.error("Use a results folder outside the repository")
    benchmark(args.case, args.output, args.st, args.steps, args.methods)
