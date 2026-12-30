"""Public Python interface, version 1.0. Tracking libraries are loaded in a subprocess."""
from copy import deepcopy
from pathlib import Path

from . import contracts as io
from .comparison import compare_steps, flow_rates
from .contracts import schema
from .droplet_results import read_result as _read
from .execution import Outcome, execute, intake
from .history import bundle
from .quality import balances, inventory_csv
from .study import Study


class IntakeError(ValueError):
    def __init__(self, message, tracking_id=None):
        super().__init__(message)
        self.document = intake(message, tracking_id).document


class Request(dict):
    def __init__(self, document, base):
        super().__init__(document)
        self.base = Path(base).resolve()


def capabilities():
    cmd = "python -m droplet_tracker "
    schemas = {p.name.split(".")[0]: cmd+"schema "+p.name.split(".")[0]
               for p in sorted(io.SCHEMAS.glob("*.schema.json"))}
    for op in io.OPERATIONS:
        schemas["parameters."+op] = schemas["parameters"]+" --operation "+op
    return dict(schema_version="1.1", tool=io.TOOL, tool_version=io.VERSION, core_schema_versions=["1.0"],
                operations=list(io.OPERATIONS), schemas=schemas,
                features=["progress", "intake_error", "evidence", "sha256", "multi_source", "offline_check",
                          "study", "study.mass", "study.mass_rate", "study.dt_s", "api.compare_steps", "api.flow_rates",
                          "replay"],
                limitations=["Static reconstructed mesh, dilute one-way spherical droplets, sphereDrag",
                             "No evaporation, breakup, coalescence, feedback or stochastic dispersion",
                             "cell and parcel require exportCellPoint. Parcel uses one frozen velocity field.",
                             "No experiment or upstream convergence is inferred. Ranking is disabled."],
                examples=[cmd+"schema parameters --operation run", cmd+"run examples/box.json --json"])


def load_request(path, *, tracking_id=None):
    try:
        path = Path(path).resolve()
        data = io.read(path)
        if not isinstance(data, dict):
            raise ValueError("Expected an object")
        return Request(data, path.parent)
    except (OSError, ValueError, RecursionError) as exc:
        raise IntakeError(str(exc), tracking_id) from exc


def derive(request, **changes):
    updated = deepcopy(request)
    updated.update(changes)
    return updated


def open_study(path, *, parent=None):
    return Study(path, parent=parent)


def replay_request(folder, *, operation, run_id, output_dir):
    """Recover the actual seed, overrides and case location without opening the flow."""
    if operation not in ("run", "validate"):
        raise ValueError("Expected run or validate")
    report, _, p = bundle(folder)
    req = Request(dict(schema_version="1.0", operation=operation, tool=io.TOOL, case_id=report["case_id"],
                       run_id=run_id, parameters=p, output_dir=str(output_dir)), Path.cwd())
    req.replay_of = Path(folder).resolve()
    return req


def check_request(target, *, scope, case_id, run_id, output_dir):
    return dict(schema_version="1.0", operation="check", tool=io.TOOL, case_id=case_id, run_id=run_id,
                parameters=dict(parameters_version="1.0", target=str(target), scope=scope), output_dir=str(output_dir))


def validate(request, **options) -> Outcome:
    return execute(request, "validate", **options)


def run(request, **options) -> Outcome:
    return execute(request, "run", **options)


def check(request, **options) -> Outcome:
    return execute(request, "check", **options)


def read_result(path, section="summary", frame=0, group=-1):
    if section == "inventory":
        return inventory_csv(read_result(path))
    if section not in ("geometry", "summary", "particles", "points", "trails"):
        raise ValueError("Unknown result section")
    raw = _read(Path(path), section, frame, group)
    if section in ("summary", "geometry"):
        data = io.loads(raw)
        if section == "summary" and data.get("version", 1) not in (1, 2, 3):
            raise ValueError("Unsupported .drops version")
        return data
    return raw
