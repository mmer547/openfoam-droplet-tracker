"""Reproduce the error and timing comparisons in docs/time-integration-verification.md."""
import sys
import tempfile
from itertools import count
from pathlib import Path
from statistics import median
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]

from test_droplet_results import config, make_case
from test_particle_verification import FALL_500, ROTATION, radial_drift, uniform_distance, wind_distance
from droplet_tracker.droplet_results import calculate


METHODS = ("start", "midpoint")


def compare_time(label, run):
    samples = {method: [] for method in METHODS}
    for method in METHODS:
        run(method)
    for i in range(6):
        for method in METHODS if i % 2 == 0 else reversed(METHODS):
            before = perf_counter()
            run(method)
            samples[method].append(1000*(perf_counter()-before))
    start, mid = (median(samples[m]) for m in METHODS)
    print(f"{label}: {start:.2f} ms, {mid:.2f} ms, ratio {mid/start:.2f}")


def main():
    print("diameter_um wind_m_s steps start_pct midpoint_pct")
    for um, wind in ((100, 10.), (500, 40.), (500, 0.)):
        d = um*1e-6
        reference = wind_distance(d, wind) if wind else FALL_500
        steps = (20, 40, 80, 160, 320)
        if wind == 40.:
            steps = (1, 2, 4, 10, *steps)  # Additional coarse-step stress test.
        for n in steps:
            args = d, wind, 0. if wind else 9.81, n
            distances = [uniform_distance(*args, integrator=m) for m in METHODS]
            print(um, wind, n, *(100*(x/reference-1) for x in distances))
    print("St step_us start_um midpoint_um")
    for st, reference in ROTATION:
        for h in (40, 20, 10, 5, 2.5):
            print(st, h, *(radial_drift(st, h, m)-reference for m in METHODS))

    compare_time("rotation", lambda m: radial_drift(.26, 5, m))
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        case = config(make_case(root/"case"))
        ids = count()
        compare_time("VTK", lambda m: calculate(dict(case, integrator=m, contact_path="chord", workers=1),
                                                root/f"{next(ids)}.drops"))


if __name__ == "__main__":
    main()
