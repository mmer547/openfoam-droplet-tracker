"""JSON contracts used by the public API, CLI and the local form adapter."""
import json
import math
import re
import sys
from copy import deepcopy
from decimal import Decimal
from pathlib import Path

from .droplet_results import checked_seed

TOOL = "openfoam-droplet-tracker"
VERSION = "1.0.0"
OPERATIONS = ("validate", "run", "check")
SCHEMAS = Path(__file__).with_name("schemas")
IDENTIFIER = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*")


class Invalid(ValueError):
    def __init__(self, message, path=None, code="input.invalid", hint="指定値と入力仕様を確認してください。"):
        super().__init__(message)
        self.path, self.code, self.hint = path, code, hint


def loads(text):
    def unique(pairs):
        data = {}
        for key, value in pairs:
            if key in data:
                raise Invalid(f"Duplicate key: {key}")
            data[key] = value
        return data

    def number(token):
        value = float(token)
        if not math.isfinite(value):
            raise Invalid("Expected a finite JSON number")
        return value

    data = json.loads(text, parse_constant=number, parse_float=number, object_pairs_hook=unique)
    # JSON escape sequences may contain unpaired surrogates.
    json.dumps(data, ensure_ascii=False).encode("utf-8")
    return data


def read(path):
    return loads(Path(path).read_text(encoding="utf-8"))


def schema(name, operation=None):
    if not re.fullmatch(r"[a-z_-]+", name) or not (SCHEMAS/(name+".schema.json")).is_file():
        raise Invalid("Unknown schema")
    spec = read(SCHEMAS/(name+".schema.json"))
    if operation is not None:
        if name != "parameters" or operation not in OPERATIONS:
            raise Invalid("Only parameters has operation-specific schemas")
        del spec["oneOf"]
        spec["$ref"] = "#/$defs/" + ("check" if operation == "check" else "tracking")
    return spec


def escape(key):
    return str(key).replace("~", "~0").replace("/", "~1")


def validate_shape(value, rule, path="", root=None):
    """Enforce the vocabulary of our bundled contracts, without a runtime dependency."""
    if root is None:
        root = rule

    def fail(expected):
        raise Invalid(f"{path or '/'}: {expected}", path, "input.schema", "schema で型・単位・範囲を確認してください。")

    def test(branch):
        try:
            validate_shape(value, branch, path, root)
            return True
        except Invalid:
            return False

    if "$ref" in rule:
        validate_shape(value, root["$defs"][rule["$ref"].split("/")[-1]], path, root)
    kind = rule.get("type")
    if kind:
        kinds = kind if isinstance(kind, list) else [kind]
        types = {"integer": (int,), "number": (int, float), "string": (str,), "object": (dict,),
                 "array": (list,), "boolean": (bool,), "null": (type(None),)}
        if not any(type(value) in types[k] for k in kinds):
            fail(f"expected {kind}")
    if "const" in rule and value != rule["const"]:
        fail(f"expected {rule['const']}")
    if "enum" in rule and value not in rule["enum"]:
        fail(f"expected one of {rule['enum']}")
    if isinstance(value, dict):
        props = rule.get("properties", {})
        for key in rule.get("required", []):
            if key not in value:
                raise Invalid(f"Missing {key}", path+"/"+escape(key), "input.required")
        for key, v in value.items():
            if not isinstance(key, str):
                fail("expected JSON object keys")
            sub = path+"/"+escape(key)
            if "propertyNames" in rule:
                validate_shape(key, rule["propertyNames"], sub, root)
            child = props.get(key, rule.get("additionalProperties"))
            if child is False:
                raise Invalid(f"Unknown key: {key}", sub, "input.unknown")
            if child:
                validate_shape(v, child, sub, root)
        if len(value) < rule.get("minProperties", 0):
            fail("too few properties")
    if isinstance(value, list):
        if not rule.get("minItems", 0) <= len(value) <= rule.get("maxItems", math.inf):
            fail("invalid array length")
        if rule.get("uniqueItems"):
            if len({json.dumps(item, sort_keys=True) for item in value}) != len(value):
                fail("duplicate array item")
        if "items" in rule:
            for i, v in enumerate(value):
                validate_shape(v, rule["items"], f"{path}/{i}", root)
    if isinstance(value, str):
        if not rule.get("minLength", 0) <= len(value) <= rule.get("maxLength", math.inf):
            fail("invalid string length")
        if "pattern" in rule and not re.search(rule["pattern"], value):
            fail("invalid text")
    if type(value) in (float, int):
        if not -sys.float_info.max <= value <= sys.float_info.max or not (
                rule.get("minimum", -math.inf) <= value <= rule.get("maximum", math.inf)):
            fail("number out of range")
        if value <= rule.get("exclusiveMinimum", -math.inf):
            fail("expected a positive number")
    for child in rule.get("allOf", []):
        validate_shape(value, child, path, root)
    if "if" in rule:
        child = rule.get("then" if test(rule["if"]) else "else")
        if child:
            validate_shape(value, child, path, root)
    if "anyOf" in rule and not any(map(test, rule["anyOf"])):
        fail("no matching alternative")
    if "oneOf" in rule and sum(map(test, rule["oneOf"])) != 1:
        fail("expected exactly one alternative")
    if "not" in rule and test(rule["not"]):
        fail("incompatible options")


GEOMETRY = {"center": "center_m", "end": "end_m", "normal": "normal", "radius": "radius_m",
            "width": "width_m", "height": "height_m", "angle": "angle_deg"}
TIME = {"start": "start_s", "end": "end_s", "duration": "injection_duration_s",
        "dt": "dt_s", "interval": "save_interval_s"}
GAS = {"gas": "fallback_density_kg_m3", "mu": "fallback_viscosity_pa_s"}


def from_form(c):
    """Keep only the controls active for this injection and tracking mode."""
    p = dict(parameters_version="1.0", case_file=c["case"], inlet=c.get("inlet") or None,
             outlets=c["outlets"], liquid_density_kg_m3=c["rho"], gravity_m_s2=c["gravity"],
             time={v: c[k] for k, v in TIME.items()}, seed=c["seed"],
             gas=dict(policy="case_first", **{v: c[k] for k, v in GAS.items() if c.get(k) is not None}),
             tracking=dict(engine=c["engine"], drag_model="sphereDrag"),
             wall=dict(interaction=c["wall"]), inlet_interaction=c.get("inlet_interaction", "escape"),
             quality_profile="inventory-v1", sources=[])
    if c["engine"] != "parcel":
        p["tracking"].update(integrator=c.get("integrator", "start"), contact_path=c.get("contact_path", "curve"))
    if c["engine"] == "vtk":
        p["sampling"] = {k: c.get(k, 0) for k in ("workers", "cell_cache_size")}
    if "rebound" in (c["wall"], p["inlet_interaction"]):
        p["wall"].update(restitution=c.get("restitution", 1), tangential_damping=c.get("tangential_damping", 0))
    for i, src in enumerate(c.get("sources", [c])):
        mode = src["mode"]
        s = dict(id=src.get("id", f"s{i+1}"), name=src.get("name", f"領域 {i+1}"),
                 shape=src.get("shape", "inlet"), mode=mode, sizes=[])
        if s["shape"] != "inlet":
            s.update({v: src[k] for k, v in GEOMETRY.items() if k in src})
        if src.get("velocity") is not None:
            s["velocity_m_s"] = src["velocity"]
        if mode != "count":
            key, unit = ("mass", "g") if mode == "mass" else ("mass_rate", "g/s")
            s[key] = dict(value=src["amount"], unit=unit)
            s["track_all"] = src.get("track_all", False)
        for row in src["rows"]:
            item = dict(diameter=dict(value=row["diameter"], unit="um"))
            if not s.get("track_all"):
                item["count"] = row.get("count")
            if mode != "count":
                item["mass_percent"] = row.get("percent")
            s["sizes"].append(item)
        p["sources"].append(s)
    return p


def scale(value, power):
    result = float(Decimal(str(value)).scaleb(power))
    if not math.isfinite(result) or result <= 0:
        raise Invalid("Unit conversion out of range", "/parameters/sources")
    return result


def normalize(parameters, operation, base, *, generate=True):
    """Resolve SI quantities without injecting form-only or disabled settings."""
    p = deepcopy(parameters)
    rule = schema("parameters", operation)
    validate_shape(p, rule, "/parameters")
    key = "target" if operation == "check" else "case_file"
    p[key] = str((Path(base)/p[key]).resolve())
    if operation == "check":
        return p
    p.setdefault("quality_profile", "inventory-v1")
    p.setdefault("gravity_m_s2", [0, 0, -9.81])
    p["seed"] = checked_seed(p.get("seed", 42), generate=generate)
    mode = p.setdefault("tracking", {})
    mode.setdefault("engine", "vtk")
    mode.setdefault("drag_model", "sphereDrag")
    if mode["engine"] != "parcel":
        mode.setdefault("integrator", "start")
        mode.setdefault("contact_path", "curve")
    if mode["engine"] == "vtk":
        sampling = p.setdefault("sampling", {})
        sampling.setdefault("workers", 0)
        sampling.setdefault("cell_cache_size", 0)
    wall = p.setdefault("wall", {})
    if "rebound" in (wall.setdefault("interaction", "rebound"), p.setdefault("inlet_interaction", "escape")):
        wall.setdefault("restitution", 1)
        wall.setdefault("tangential_damping", 0)
    ids = set()
    for i, s in enumerate(p["sources"]):
        path = f"/parameters/sources/{i}"
        if s["id"] in ids or not IDENTIFIER.fullmatch(s["id"]):
            raise Invalid("Invalid or duplicate source ID", path+"/id")
        ids.add(s["id"])
        if s["shape"] == "rectangle":
            s.setdefault("angle_deg", 0)
        if s["mode"] != "count":
            s.setdefault("track_all", False)
            key, unit = ("mass", "kg") if s["mode"] == "mass" else ("mass_rate", "kg/s")
            q = s[key]
            if q["unit"] != unit:
                q.update(value=scale(q["value"], -3), unit=unit)
            if s["mode"] == "rate" and p["time"]["injection_duration_s"] <= 0:
                raise Invalid("Rate requires positive duration", "/parameters/time/injection_duration_s")
            if abs(math.fsum(r["mass_percent"] for r in s["sizes"])-100) > 1e-8:
                raise Invalid("Mass shares must sum to 100%", path+"/sizes", "input.mass_fraction_sum")
        for row in s["sizes"]:
            q = row["diameter"]
            if q["unit"] == "um":
                q.update(value=scale(q["value"], -6), unit="m")
    validate_shape(p, rule, "/parameters")
    return p


def to_form(p):
    c = dict(case=p["case_file"], inlet=p["inlet"], outlets=p["outlets"], rho=p["liquid_density_kg_m3"],
             gravity=p["gravity_m_s2"], seed=p["seed"], inlet_interaction=p["inlet_interaction"],
             **{k: p["time"][v] for k, v in TIME.items()}, **{k: p["gas"].get(v) for k, v in GAS.items()},
             **p.get("sampling", {}))
    c.update({k: v for k, v in p["tracking"].items() if k != "drag_model"})
    c.update({"wall" if k == "interaction" else k: v for k, v in p["wall"].items()})
    sources = []
    for s in p["sources"]:
        src = dict(id=s["id"], name=s["name"], shape=s["shape"], velocity=s.get("velocity_m_s"),
                   mode=s["mode"], rows=[], **{k: s[v] for k, v in GEOMETRY.items() if v in s})
        if s["mode"] != "count":
            amount = s["mass" if s["mode"] == "mass" else "mass_rate"]["value"]
            src.update(amount=scale(amount, 3), track_all=s["track_all"])
        for item in s["sizes"]:
            row = dict(diameter=scale(item["diameter"]["value"], 6))
            if "count" in item:
                row["count"] = item["count"]
            if "mass_percent" in item:
                row["percent"] = item["mass_percent"]
            src["rows"].append(row)
        sources.append(src)
    if len(sources) == 1 and (src["id"], src["name"], src["shape"]) == ("s1", "領域 1", "inlet"):
        c.update({k: v for k, v in src.items() if k not in ("id", "name", "shape")})
    else:
        c["sources"] = sources
    return c
