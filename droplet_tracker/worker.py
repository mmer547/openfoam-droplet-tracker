"""Isolate VTK output from the public JSON channel and the GUI server."""
import platform
import sys
import time
import traceback
from pathlib import Path

from .contracts import read
from .droplet_results import calculate
from .history import write


def main(folder):
    import numpy
    import vtk
    c = read(folder/"form.json")
    operation = c.pop("operation")
    last = -1.
    tracking = False

    def progress(group, t):
        nonlocal last, tracking
        tracking = True
        now = time.monotonic()
        if now-last > .2 or t in (c["start"], c["end"]):
            write(folder/"step.json", dict(group=group, time=t))
            last = now

    info = dict(python=platform.python_version(), numpy=numpy.__version__, vtk=vtk.vtkVersion.GetVTKVersion(),
                random_generator=type(numpy.random.default_rng(0).bit_generator).__name__,
                executable=Path(sys.executable).name)
    if Path(sys.executable).stem.lower() == "pvpython":
        import paraview
        info["paraview"] = paraview.__version__
    try:
        path = folder/"result.drops" if operation == "run" else None
        s = calculate(c, path, progress, diagnostics=info)
        for key in ("gas_properties", "gas", "mu", "nu", "flow_times", "steady", "stride",
                    "walls", "patches", "workers_used", "cache_used", "contact_model"):
            info[key] = s[key]
        info["groups"] = [{k: v for k, v in g.items() if k != "inventory"} for g in s["groups"]]
    except Exception as exc:
        traceback.print_exc()
        rejected = not tracking and isinstance(exc, (ValueError, FileNotFoundError, OverflowError))
        write(folder/"failure.json", dict(rejected=rejected, message=str(exc) or type(exc).__name__))
        return 1
    write(folder/"info.json", info)
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1])))
