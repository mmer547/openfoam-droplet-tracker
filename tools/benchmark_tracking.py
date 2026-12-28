"""Replay a saved VTK run and check every stored particle record at each worker count."""
import argparse
import gc
import json
import os
import sqlite3
import sys
import tempfile
import time
import zlib
from contextlib import closing
from itertools import zip_longest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import track_particles  # Load VTK before timing the calculation.
from droplet_results import calculate, read_result


def verify(expected, actual):
    left, right = [json.loads(read_result(p, "summary")) for p in (expected, actual)]
    for key in ("times", "patches", "outlets", "groups"):
        if left[key] != right[key]:
            raise AssertionError(f"Mismatch in {key}")
    query = "SELECT g, frame, data FROM points ORDER BY g, frame"
    with closing(sqlite3.connect(expected.resolve().as_uri()+"?mode=ro", uri=True)) as a, \
            closing(sqlite3.connect(actual.resolve().as_uri()+"?mode=ro", uri=True)) as b:
        for x, y in zip_longest(a.execute(query), b.execute(query)):
            if not x or not y or x[:2] != y[:2] or zlib.decompress(x[2]) != zlib.decompress(y[2]):
                raise AssertionError(f"Mismatch at (group, frame) {(x or y)[:2]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="original .drops file")
    parser.add_argument("--case", type=Path, help="replacement .foam path if the case moved")
    parser.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4, 8, 16])
    parser.add_argument("--cell-cache-size", type=int, default=0, help="0 selects automatic sizing")
    parser.add_argument("--count", type=int, help="change to this many representative particles per size")
    parser.add_argument("--end", type=float, help="override end time [s]")
    args = parser.parse_args()
    config = json.loads(read_result(args.reference, "summary"))
    # Results predating the finite-radius model used point-particle walls.
    config.setdefault("contact_model", "point")
    if config["engine"] != "vtk":
        parser.error("The reference must use VTK sampling")
    if args.case:
        config["case"] = str(args.case)
    if args.count is not None:
        if config["mode"] == "count":
            parser.error("--count requires a mass or mass-flow run")
        config["track_all"] = False
        for row in config["rows"]:
            row["count"] = args.count
    if args.end is not None:
        config["end"] = args.end
    changed = args.count is not None or args.end is not None
    with tempfile.TemporaryDirectory() as folder:
        reference = args.reference
        for workers in dict.fromkeys([1, *args.workers]):
            result = Path(folder)/f"run-{workers}.drops"
            gc.collect()
            start = time.perf_counter()
            summary = calculate(dict(config, workers=workers, cell_cache_size=args.cell_cache_size), result)
            elapsed = time.perf_counter()-start
            if workers == 1:
                baseline = elapsed
                if changed:
                    reference = result
            if result != reference:
                verify(reference, result)
            status = "baseline" if reference == result else "match"
            line = (f"workers={summary['workers_used']} cache={summary['cache_used']} "
                    f"seconds={elapsed:.3f} speedup={baseline/elapsed:.2f} {status}\n")
            os.write(1, line.encode("ascii"))


if __name__ == "__main__":
    main()
