"""Read single-phase OpenFOAM material inputs without loading the mesh or VTK."""
import gzip
import math
import re
from pathlib import Path


DIMENSIONS = {"rho": (1, -3, 0, 0, 0, 0, 0), "nu": (0, 2, -1, 0, 0, 0, 0),
              "mu": (1, -1, -1, 0, 0, 0, 0)}


def _file(path):
    if path.is_file():
        return path
    compressed = path.with_name(path.name+".gz")
    return compressed if compressed.is_file() else None


def _text(path, limit=-1):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as stream:
        body = stream.read(limit).decode("latin1")
    return re.sub(r"/\*.*?\*/|//[^\n]*", " ", body, flags=re.S)


def steady_case(marker):
    """Iteration numbers from a steady solver are not particle times."""
    def dictionary(name):
        path = _file(Path(marker).parent / "system" / name)
        return _text(path) if path else ""

    ddt = re.search(r"\bddtSchemes\s*\{([^{}]*)\}", dictionary("fvSchemes"))
    if ddt:
        default = re.search(r"\bdefault\s+([\w]+)\s*;", ddt[1])
        if default:
            return default[1] == "steadyState"
    return bool(re.search(r"\bapplication\s+simpleFoam\s*;", dictionary("controlDict")))


def _units(key, units, source):
    if tuple(map(float, units.split())) != DIMENSIONS[key]:
        raise ValueError(f"{source} の {key} の次元が不正です。期待値 {DIMENSIONS[key]}")


def _constants(path):
    # Limit the search to single-fluid entries. A phase, a particle or a
    # reference density in an unrelated subdictionary is not the gas density.
    scope = []
    for token in re.split(r"([{}])", _text(path)):
        if token == "{":
            scope.append(name)
        elif token == "}":
            if scope:
                scope.pop()
        else:
            entries = token.split(";")
            name = entries[-1].strip()
            for entry in entries[:-1]:
                entry = re.sub(r"(?m)^\s*#include[^\n]*", "", entry).strip()
                match = re.match(r"^(rho|nu|mu)\s+(.+)$", entry, re.S)
                if not match:
                    continue
                key, value = match.groups()
                section = "equationOfState" if key == "rho" else "transport"
                if scope and scope not in ([section], ["mixture", section]):
                    continue
                source = "constant/"+path.name
                # Both "nu [..] value" and "nu nu [..] value" occur in cases.
                scalar = re.fullmatch(rf"(?:{key}\s+)?(?:\[([^\]]+)\]\s*)?(\S+)", value)
                if not scalar:
                    raise ValueError(f"{source} の {key} は数値で指定してください。")
                if scalar[1]:
                    _units(key, scalar[1], source)
                try:
                    number = float(scalar[2])
                except ValueError:
                    raise ValueError(f"{source} の {key} を数値として読み取れません。") from None
                if not math.isfinite(number) or number <= 0:
                    raise ValueError(f"{source} の {key} は正の有限値にしてください。")
                yield key, dict(source=source, value=number)


def gas_properties(marker):
    root = Path(marker).parent
    times = []
    for folder in root.iterdir():
        try:
            t = float(folder.name)
        except ValueError:
            continue
        if math.isfinite(t) and folder.is_dir() and _file(folder/"U"):
            times.append((t, folder))
    times.sort()
    if steady_case(marker):
        times = times[-1:]
    props = {}
    for key in DIMENSIONS:
        if key == "mu" and "nu" in props:
            continue
        files = [_file(folder/key) for _, folder in times]
        if not any(files):
            continue
        for (_, folder), path in zip(times, files):
            if not path:
                raise ValueError(f"{folder.name}/{key} がありません。U と同じ時刻に保存してください。")
            header = _text(path, 16384).split("internalField", 1)[0]
            units = re.search(r"\bdimensions\s*\[([^\]]+)\]", header)
            if not units or not re.search(r"\bclass\s+volScalarField\s*;", header):
                raise ValueError(f"{folder.name}/{key} は次元を指定した volScalarField が必要です。")
            _units(key, units[1], f"{folder.name}/{key}")
        source = times[0][1].name if len(times) == 1 else "各時刻"
        props[key] = dict(source=f"{source}/{key}", field=True)
    for name in ("transportProperties", "physicalProperties", "thermophysicalProperties"):
        path = _file(root/"constant"/name)
        if path:
            for key, entry in _constants(path):
                props.setdefault(key, entry)
    if "nu" in props and "mu" in props:
        del props["nu" if props["mu"].get("field") else "mu"]
    return props
