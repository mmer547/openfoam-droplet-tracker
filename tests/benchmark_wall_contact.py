"""Reproduce the contact comparisons in docs/wall-contact-verification.md."""
import io
import math
import sys
import tempfile
from contextlib import redirect_stdout
from itertools import count
from pathlib import Path
from statistics import median
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]

from test_droplet_results import calculate, config, make_case
from test_particle_verification import ContactTests, ceiling


def compare_time(label, run):
    samples = {"chord": [], "curve": []}
    for i in range(7):
        for method in samples if i % 2 == 0 else reversed(samples):
            before = perf_counter()
            run(method)
            if i:
                samples[method].append(1000*(perf_counter()-before))
    chord, curve = (median(v) for v in samples.values())
    print(f"{label}: chord {chord:.3f} ms, curve {curve:.3f} ms, ratio {curve/chord:.2f}")


def main():
    case = ContactTests()
    gaps = [1.962e-6, 2.943e-6, 3.1392e-6]
    print("radius_um step_us method contact_us_by_gap (nan = no contact)")
    for radius in (0., 6e-6):
        wall = ceiling(radius, wall_interaction="stick")
        for step in (500, 250, 125, 62.5, 31.25, 15.625, 7.8125):
            for method in ("chord", "curve"):
                result = case.launch(wall, radius, gaps, step*1e-6, contact_path=method)
                times = {i: t*1e6 for i, status, patch, t, point in result.events}
                print(radius*1e6, step, method, *(times.get(i, math.nan) for i in range(3)))

    wall = ceiling(6e-6, wall_interaction="stick")
    compare_time("ceiling", lambda m: case.launch(wall, 6e-6, gaps*32, .0005, contact_path=m))
    with tempfile.TemporaryDirectory() as folder:
        root, ids = Path(folder), count()
        inputs = dict(config(make_case(root/"case")), mode="mass", workers=1,
                      velocity=[1., 0., -3.], rows=[dict(diameter=2000, count=32, percent=40),
                                                    dict(diameter=20, count=16, percent=60)])

        def run(method):
            with redirect_stdout(io.StringIO()):
                return calculate(dict(inputs, contact_path=method), root/f"{next(ids)}.drops")

        compare_time("VTK", run)
        for method in ("chord", "curve"):
            for group in run(method)["groups"]:
                print(method, group["diameter_um"], group["inventory"][-1],
                      group["mass_kg"]*group["count"]*1000, "g")


if __name__ == "__main__":
    main()
