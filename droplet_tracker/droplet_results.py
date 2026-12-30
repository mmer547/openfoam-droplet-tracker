"""Weighted droplet inventories and seekable, self-contained analysis files."""
import csv
import io
import json
import math
import secrets
import sqlite3
import struct
import zlib
from contextlib import closing
from itertools import chain
from pathlib import Path
from types import SimpleNamespace
from urllib.parse import quote

from .gas_properties import gas_properties
from .parallel_sampling import sampling_plan

DEPOSITS = -1
PARTICLES = -2


def positive(value, label):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{label}には正の有限値を指定してください。")
    return value


def resolve_gas(config, properties):
    gas = (properties["rho"].get("value") if "rho" in properties
           else positive(config.get("gas"), "気体密度"))
    nu = properties.get("nu", {}).get("value")
    if "nu" in properties:
        mu = positive(gas*nu, "気体の粘性係数") if gas and nu else None
    elif "mu" in properties:
        mu = properties["mu"].get("value")
    else:
        mu = positive(config.get("mu"), "気体の粘性係数")
    return dict(config, gas=gas, nu=nu, mu=mu, gas_properties=properties)


def sampling_settings(config, groups):
    count = max((g["count"] for g in groups), default=0)
    plan = sampling_plan(count, config.get("workers", 0), config.get("cell_cache_size", 0))
    return plan if config["engine"] == "vtk" else (1, 0)


def check_vector(v):
    if (not isinstance(v, (list, tuple)) or len(v) != 3 or
            not all(type(x) in (int, float) and math.isfinite(x) for x in v)):
        raise ValueError("ベクトルは有限の3成分で指定してください。")


def checked_seed(seed, *, generate=False):
    # Keep automatic mode in defaults. Resolve it only for a preview or an actual run.
    if seed is None:
        return secrets.randbits(32) if generate else None
    if type(seed) is not int or seed < 0:
        raise ValueError("乱数シードは空欄にするか、0 以上の整数を指定してください。")
    return seed


def prepare(config, *, for_defaults=False):
    groups = injection_groups(config, for_defaults=for_defaults)
    sampling_settings(config, groups)
    if config["wall"] not in ("stick", "rebound") or config["engine"] not in ("vtk", "cell", "parcel"):
        raise ValueError("壁条件または追跡方法が不正です。")
    integrator = config.get("integrator", "start")
    if integrator not in ("start", "midpoint"):
        raise ValueError("時間積分の方法を選択してください。")
    if config["engine"] == "parcel" and integrator == "midpoint":
        raise ValueError("セル面追跡では中点評価を使用できません。")
    if config.get("contact_path", "curve") not in ("curve", "chord"):
        raise ValueError("境界との交差判定の方法を選択してください。")
    if config["engine"] == "parcel" and "contact_path" in config:
        raise ValueError("セル面追跡では境界との交差判定の方法を変更できません。")
    inlet_interaction = config.get("inlet_interaction", "escape")
    if inlet_interaction not in ("escape", "rebound"):
        raise ValueError("入口に戻った液滴の扱いを選択してください。")
    if "rebound" in (config["wall"], inlet_interaction):
        for key, default, label in (("restitution", 1., "法線反発係数"),
                                    ("tangential_damping", 0., "接線減衰係数")):
            value = config.get(key, default)
            if type(value) not in (int, float) or not 0 <= value <= 1:
                raise ValueError(f"{label}は 0 以上 1 以下の数値で指定してください。")
    properties = config.get("gas_properties", {})
    if not properties.get("rho", {}).get("field") and (not for_defaults or config["gas"] is not None):
        positive(config.get("gas"), "気体密度")
    if config.get("mu") is not None or (not for_defaults and not any(p.get("field") for p in properties.values())):
        positive(config.get("mu"), "気体の粘性係数")
    dt = positive(config["dt"], "時間刻み")
    positive(config["interval"], "保存間隔")
    start, end, duration = (config[k] for k in ("start", "end", "duration"))
    if not all(math.isfinite(x) for x in (start, end, duration)) or end <= start or start+dt <= start:
        raise ValueError("開始・終了時刻と時間刻みを確認してください。")
    if duration < 0 or duration > end-start + math.ulp(end):
        raise ValueError("投入時間は追跡期間内にしてください。")
    checked_seed(config["seed"])
    check_vector(config["gravity"])
    if "sources" not in config and config.get("velocity") is not None:
        check_vector(config["velocity"])
    if not for_defaults:
        outlets = config["outlets"]
        inlet = config.get("inlet")
        if not inlet and ("sources" not in config or inlet_interaction == "rebound" or
                          any(s["shape"] == "inlet" for s in config["sources"])):
            raise ValueError("境界面からの投入や入口での反発には入口を指定してください。")
        if not outlets or len(set(outlets)) != len(outlets) or inlet in outlets:
            raise ValueError("入口と異なる出口を1つ以上指定してください。")
    if groups and not any(g["count"] for g in groups):
        raise ValueError("全粒径で四捨五入後の液滴数が0個です。投入量を増やしてください。")
    return groups


def injection_groups(config, *, for_defaults=False):
    """Use the same mass and integer counts for the GUI preview and the tracker."""
    if "sources" not in config:
        return diameter_groups(config, for_defaults)
    from .injection import validate_source
    sources = config["sources"]
    if not isinstance(sources, list) or not sources:
        raise ValueError("投入領域を1つ以上指定してください。")
    groups = []
    for index, source in enumerate(sources):
        try:
            validate_source(source)
            if source.get("velocity") is not None:
                check_vector(source["velocity"])
            settings = dict(source, duration=config["duration"], rho=config["rho"])
            sizes = diameter_groups(settings, for_defaults)
            if sizes and not any(g["count"] for g in sizes):
                raise ValueError("全粒径で四捨五入後の液滴数が0個です。投入量を増やしてください。")
        except ValueError as exc:
            raise ValueError(f"投入領域 {index+1}：{exc}") from exc
        groups.extend(dict(g, source=index) for g in sizes)
    if sum(g["count"] for g in groups) > 2**53-1:
        raise ValueError("追跡数の合計が画面で正確に扱える整数の範囲を超えています。")
    return groups


def diameter_groups(config, for_defaults):
    mode = config["mode"]
    if mode not in ("count", "rate", "mass"):
        raise ValueError("投入方式を選択してください。")
    all_drops = config.get("track_all", False)
    if not isinstance(all_drops, bool) or (all_drops and mode not in ("mass", "rate")):
        raise ValueError("質量から全滴を追跡するには総質量または質量流量を指定してください。")
    rho = config["rho"]
    if not for_defaults or rho is not None:
        positive(rho, "液体密度")
    rows = config["rows"]
    if not rows or len(set(r["diameter"] for r in rows)) != len(rows):
        raise ValueError("異なる粒径を1つ以上指定してください。")
    if mode != "count":
        duration = positive(config["duration"], "投入時間") if mode == "rate" else 1
        total = positive(config["amount"], "投入量") * .001 * duration
        pct = math.fsum(positive(r["percent"], "質量比") for r in rows)
        if not math.isclose(pct, 100, rel_tol=0., abs_tol=1e-8):
            raise ValueError("粒径別の質量比は合計 100 % にしてください。")
    groups = []
    for row in rows:
        d = positive(row["diameter"], "粒径")
        n = row.get("count")
        if not all_drops and (type(n) is not int or n < 1):
            raise ValueError("各粒径の追跡数は正の整数で指定してください。")
        if for_defaults and rho is None:
            continue
        one = positive(rho * math.pi/6 * (d * 1e-6)**3, "液滴質量")
        m = one
        if mode != "count":
            target = positive(total * row["percent"]/pct, "粒径別の投入質量")
            if all_drops:
                # Round half up per size, without rescaling the mass of a physical drop.
                drops = positive(target / one, "液滴数")
                fraction, whole = math.modf(drops)
                # Converting g to kg and µm to m can put a half tie a few ulps below .5.
                tolerance = min(4 * math.ulp(drops), 1e-10)
                n = int(whole) + int(fraction >= .5 - tolerance)
            else:
                m = positive(target / n, "代表粒子質量")
        groups.append(dict(diameter_um=d, count=n, weight=positive(m/one, "換算個数"),
                           mass_kg=m, inventory=[]))
    if all_drops and sum(g["count"] for g in groups) > 2**53-1:
        raise ValueError("液滴数が画面で正確に扱える整数の範囲を超えています。投入量を減らしてください。")
    return groups


def surface_data(patches):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    result = []
    for name, mesh in patches.items():
        count = mesh.GetNumberOfPolys()
        if not count:
            continue
        if count > 6000:
            simplify = vtk.vtkDecimatePro()
            simplify.SetInputData(mesh)
            simplify.SetTargetReduction(1-6000/count)
            simplify.BoundaryVertexDeletionOff()
            simplify.Update()
            mesh = simplify.GetOutput()
        points = vtk_to_numpy(mesh.GetPoints().GetData())
        ids = vtk_to_numpy(mesh.GetPolys().GetConnectivityArray())
        result.append(dict(name=name, triangles=points[ids].ravel().tolist()))
    return result


class Recorder:
    """Save live points per frame. Store permanent deposits only once, in event order."""
    def __init__(self, db, summary, index, progress):
        import numpy as np
        self.db, self.index, self.progress = db, index, progress
        self.summary = summary
        self.group = summary["groups"][index]
        self.birth = np.full(self.group["count"], np.nan)
        self.fate = np.ones(len(self.birth), dtype=np.int32)
        self.patch = np.full(len(self.birth), -1, dtype=np.int32)
        self.at = np.full(len(self.birth), summary["end"], dtype=float)
        self.patch_ids = {name: i for i, name in enumerate(summary["patches"])}
        self.column = {patch: 5+i for i, patch in enumerate(summary["outlets"])}
        # Version 2 appends inlet escape after the outlet columns.
        self.inlet_column = 5+len(self.column)
        self.counts = [0]*(self.inlet_column+1)
        self.deposits = []
        self.step = 0
        self.last_step = None
        self.seed_digest = None

    def observe_seeds(self, seeds):
        import hashlib
        import numpy as np
        self.seed_digest = hashlib.sha256(np.ascontiguousarray(seeds, dtype="<f8")).hexdigest()

    def inject(self, ids, times):
        self.birth[ids] = times
        self.counts[0] += len(ids)

    def pack(self, xyz, ids, deposited=math.nan):
        import numpy as np
        data = np.empty((len(ids), 7), dtype="<f8")
        data[:, :3] = xyz
        data[:, 3] = self.birth[ids]
        data[:, 4] = self.index
        data[:, 5] = ids
        data[:, 6] = deposited
        if not np.isfinite(data[:, :4]).all():
            raise ValueError("粒子位置または投入時刻が不正です。")
        return data.tobytes()

    def terminal(self, times, xyz, ids, status, patch):
        if (self.fate[ids] != 1).any():
            raise RuntimeError("同じ粒子が複数回終了しました。")
        col = (self.column[patch] if status == "escaped" else
               {"deposited": 2, "boundary": 3, "outside": 4}[status])
        if status == "boundary" and patch == self.summary["inlet"]:
            col = self.inlet_column
        self.fate[ids] = col
        self.at[ids] = times
        self.patch[ids] = self.patch_ids[patch] if patch else -1
        self.counts[col] += len(ids)
        if status == "deposited":
            self.deposits.append(self.pack(xyz, ids, times))

    def due(self, end):
        self.step += 1
        self.last_step = end
        s = self.summary
        if self.step % 25 == 1:
            self.progress(self.index, end)
        # Avoid a nearly duplicate final frame from accumulated roundoff.
        return end == s["end"] or (self.step % s["stride"] == 0 and
                                   s["start"]+self.step*s["dt"] < s["end"]-1e-9*s["dt"])

    def save(self, frame, raw):
        self.db.execute("INSERT INTO points VALUES (?,?,?)",
                        (self.index, frame, zlib.compress(raw, 1)))

    def snapshot(self, end, ids, xyz):
        self.counts[1] = len(ids)
        if sum(self.counts[1:]) != self.counts[0] or (self.fate[ids] != 1).any():
            raise RuntimeError("粒子の個数収支が一致しません。")
        frame = len(self.group["inventory"])
        if len(ids):
            self.save(frame, self.pack(xyz, ids))
        self.group["inventory"].append(self.counts.copy())
        if self.summary["times"][frame] != self.summary["end"]:
            self.summary["times"][frame] = end

    def finish(self):
        import numpy as np
        inventory = self.group["inventory"]
        if self.counts[0] != len(self.birth):
            raise RuntimeError("未投入の粒子があります。")
        # The tracker exits early if all particles have terminated.
        self.counts[1] = int((self.fate == 1).sum())
        if self.counts[1] and len(inventory) != len(self.summary["times"]):
            raise RuntimeError("保存時刻に対応する位置がありません。")
        while len(inventory) < len(self.summary["times"]):
            inventory.append(self.counts.copy())
        if self.deposits:
            self.save(DEPOSITS, b"".join(self.deposits))
        if any(sum(row[1:]) != row[0] for row in inventory):
            raise RuntimeError("保存した収支が一致しません。")
        # Cross-check the cumulative counters against each particle's last state.
        final = np.bincount(self.fate, minlength=len(self.counts))
        if not np.array_equal(final[1:], inventory[-1][1:]) or not np.isfinite(self.birth).all():
            raise RuntimeError("粒子別の終了状態と集計結果が一致しません。")
        records = np.rec.fromarrays([self.birth, self.at, self.fate, self.patch],
                                    formats=["<f8", "<f8", "<i4", "<i4"])
        self.save(PARTICLES, records.tobytes())


def calculate(config, path, progress=lambda group, t: None, *, diagnostics=None):
    """Run in a worker process. Only this process needs NumPy, VTK and the case."""
    from track_particles import CellPointFlow, Flow
    marker = Path(config["case"]).resolve(strict=True)
    properties = gas_properties(marker)
    config = resolve_gas(config, properties)
    groups = prepare(config)
    config["seed"] = checked_seed(config["seed"], generate=True)
    if "sources" in config:
        config.setdefault("inlet", None)
        # Rows are stored in source order, including sizes that round to zero.
        counts = iter(g["count"] for g in groups)
        config["sources"] = [
            dict(source, rows=[dict(r, count=next(counts)) for r in source["rows"]])
            for source in config["sources"]]
    elif config.get("track_all"):
        config["rows"] = [dict(r, count=g["count"]) for r, g in zip(config["rows"], groups)]
    workers, cache = sampling_settings(config, groups)
    flow = Flow(marker, cache, workers) if config["engine"] == "vtk" else CellPointFlow(marker)
    with closing(flow):
        flow.enable_gas_fields(properties)
        if diagnostics is not None:
            flow.sample_pairs = set()
        summary = record_groups(config, path, progress, groups, flow, marker, workers, cache, diagnostics)
        if diagnostics is not None:
            if config["engine"] == "parcel":
                flow.sample_pairs.add((0, 0))
            diagnostics.update(sample_pairs=[[float(flow.times[a]), float(flow.times[b])]
                                             for a, b in sorted(flow.sample_pairs)])
        return summary


def check_positions(config, groups, flow, patches, walls, model):
    """Check all releases before tracking, keeping only one size in memory."""
    from .injection import source_seeds
    for index, group in enumerate(groups):
        source = config["sources"][group["source"]]
        if source["shape"] == "inlet" or not group["count"]:
            continue
        d = group["diameter_um"]
        radius = 0. if model in ("point", "point-slide") else d*5e-7
        _, outside, overlap = source_seeds(source, group["count"], config["seed"]+index,
                                          flow, patches, walls, radius)
        if outside.any() or overlap.any():
            raise ValueError(f"投入領域 {group['source']+1}（粒径 {d:g} µm）に領域外 {outside.sum()} 個、"
                             f"壁面と重なる点 {overlap.sum()} 個があります。投入条件を修正してください。")


def record_groups(config, path, progress, groups, flow, marker, workers, cache, diagnostics=None):
    from track_particles import Boundaries, run, wall_names
    patches = flow.boundary_surfaces()
    outlets = config["outlets"]
    for name in ([config["inlet"]] if config["inlet"] else []) + outlets:
        if name not in patches or not patches[name].GetNumberOfPolys():
            raise ValueError(f"有効な境界面がありません ({name})。候補 {', '.join(patches)}")
    walls = wall_names(marker) - {config["inlet"], *outlets}
    inlet_interaction = config.setdefault("inlet_interaction", "escape")
    if "rebound" in (config["wall"], inlet_interaction):
        config.setdefault("restitution", 1.)
        config.setdefault("tangential_damping", 0.)
    else:
        config.pop("restitution", None)
        config.pop("tangential_damping", None)
    options = dict(wall_interaction=config["wall"], restitution=config.get("restitution", 1.),
                   tangential_damping=config.get("tangential_damping", 0.),
                   rebound_inlet=config["inlet"] if inlet_interaction == "rebound" else None)
    model = config.get("contact_model", "radius-slide") if config["engine"] == "vtk" and walls else "point"
    if config["engine"] != "parcel":
        config.setdefault("contact_path", "curve")
    if "sources" in config:
        check_positions(config, groups, flow, patches, walls, model)
    # Original geometry is for display only. Build a locator just for the
    # collision surface used by the current diameter (or one shared point model).
    bounds = [p.GetBounds() for p in patches.values() if p.GetNumberOfPolys()]
    bounds = [(max if i % 2 else min)(axis) for i, axis in enumerate(zip(*bounds))]
    boundaries = Boundaries(patches, walls, set(outlets), **options) if model == "point" else None
    start, end, dt = (config[k] for k in ("start", "end", "dt"))
    if len(flow.times) > 1 and (start < flow.times[0] or end > flow.times[-1]):
        raise ValueError("追跡期間が保存時刻の範囲外です。")
    if config["engine"] == "parcel" and len(flow.times) != 1:
        raise ValueError("セル面追跡には1時刻の固定場が必要です。")
    stride = max(1, math.ceil(config["interval"]/dt - 1e-10))
    frames = math.ceil(((end-start)/dt-1e-9)/stride)
    summary = dict(config, groups=groups, stride=stride, walls=sorted(walls), contact_model=model,
                   workers_used=workers, cache_used=cache,
                   flow_times=flow.times.tolist(), steady=getattr(flow, "steady", False),
                   patches=list(patches), case=str(marker), bounds=bounds, version=3 if "sources" in config else 2)
    if path is None:
        # Validate geometry and the first field without advancing or storing any particles.
        flow.sample_values(0)
        if config["engine"] == "parcel":
            from .parcel_tracking import ParcelTracker
            ParcelTracker(flow.sampler, boundaries.names, 1, groups[0]["diameter_um"]*1e-6,
                          config["rho"], config["gas"], config["mu"], config["gravity"], 1.)
        if model != "point":
            from .finite_wall import contact_boundaries
            for group in groups:
                if group["count"]:
                    args = SimpleNamespace(diameter=group["diameter_um"]*1e-6, patch=config["inlet"])
                    contact_boundaries(patches, walls, set(outlets), args, model, **options)
        return summary
    summary["times"] = [start+i*stride*dt for i in range(1, frames)] + [end]
    with closing(sqlite3.connect(path)) as db:
        db.execute("CREATE TABLE metadata (key TEXT PRIMARY KEY, value BLOB)")
        db.execute("CREATE TABLE points (g INTEGER, frame INTEGER, data BLOB, PRIMARY KEY(g,frame))")
        def metadata(key, data):
            raw = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()
            db.execute("INSERT INTO metadata VALUES (?,?)", (key, zlib.compress(raw)))
        metadata("geometry", surface_data(patches))
        for index, group in enumerate(groups):
            progress(index, start)
            recorder = Recorder(db, summary, index, progress)
            source = config["sources"][group["source"]] if "source" in group else config
            inlet = config["inlet"] if source.get("shape", "inlet") == "inlet" else None
            args = SimpleNamespace(
                case=marker, patch=inlet, outlet=outlets, wall=[], wall_interaction=config["wall"],
                start=start, end=end, dt=dt, injection_duration=config["duration"], seed=config["seed"]+index,
                count=group["count"], diameter=group["diameter_um"]*1e-6, liquid_density=config["rho"],
                gas_density=config["gas"], gas_viscosity=config["mu"], gas_nu=config["nu"],
                gravity=config["gravity"], integrator=config.get("integrator", "start"),
                contact_path=config.get("contact_path"),
                initial_velocity=source.get("velocity"), tau=0., parcel_tracking=config["engine"] == "parcel",
                output=None, flow_csv=None, track_interval=None)
            fallbacks = 0
            if group["count"]:
                contact = boundaries
                if model != "point":
                    from .finite_wall import contact_boundaries
                    contact = contact_boundaries(patches, walls, set(outlets), args, model, **options)
                seeds = None
                if not inlet:
                    from .injection import sample_source
                    seeds = sample_source(source, args.count, args.seed)
                fallbacks = run(args, flow=flow, patches=patches, boundaries=contact, observer=recorder, seeds=seeds)
            if args.integrator == "midpoint":
                group["midpoint_fallbacks"] = fallbacks
            recorder.finish()
            if diagnostics is not None:
                diagnostics.setdefault("integration", []).append(dict(
                    group=index, steps=recorder.step, last_step_s=recorder.last_step,
                    seed_positions_sha256=recorder.seed_digest, evaluated_until_s=end))
            progress(index, end)
        metadata("summary", summary)
        db.commit()
        return summary


def particle_csv(db, summary):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(["diameter_um", "id", "injection_s", "last_s", "status", "patch",
                     "drops_per_particle", "kg_per_particle"] + (["source"] if "sources" in summary else []))
    labels = ["", "active", "deposited", "boundary", "outside", *(["escaped"]*len(summary["outlets"])),
              "inlet_escape"]
    for i, group in enumerate(summary["groups"]):
        source = [group["source"]] if "sources" in summary else []
        row = db.execute("SELECT data FROM points WHERE g=? AND frame=?", (i, PARTICLES)).fetchone()
        particles = struct.iter_unpack("<ddii", zlib.decompress(row[0]))
        for pid, (birth, end, fate, patch) in enumerate(particles):
            name = summary["patches"][patch] if patch >= 0 else ""
            if name.startswith(("=", "+", "-", "@")):
                name = "'"+name
            writer.writerow([group["diameter_um"], pid, birth, end, labels[fate],
                             name, group["weight"], group["mass_kg"]] + source)
    return stream.getvalue().encode("utf-8-sig")


def trajectory_data(db, summary, group):
    """Return an ID stride, then (x,y,z,group,id,frame) for each saved vertex."""
    groups = [(i, g["inventory"]) for i, g in enumerate(summary["groups"]) if group in (-1, i)]
    # Keep a stable subset of IDs for large results, never decimate along a path.
    count = sum(sum(row[1] for row in inv) + inv[-1][2] for _, inv in groups)
    stride = max(1, math.ceil(count / 200_000))
    data = bytearray(struct.pack("<d", stride))
    vertex = struct.Struct("<6d")
    for i, inventory in groups:
        for frame in chain(range(len(inventory)), (DEPOSITS,)):
            n = inventory[-1][2] if frame == DEPOSITS else inventory[frame][1]
            if not n:
                continue
            row = db.execute("SELECT data FROM points WHERE g=? AND frame=?", (i, frame)).fetchone()
            raw = zlib.decompress(row[0]) if row else b""
            if len(raw) != n*56:
                raise ValueError("軌跡の位置データが不足しています。")
            # Deposits are stored once, in the same order as the cumulative inventory.
            at = 0 if frame == DEPOSITS else frame
            for k, (x, y, z, _, index, pid, _) in enumerate(struct.iter_unpack("<7d", raw)):
                if stride > 1 and int(pid) % stride:
                    continue
                if frame == DEPOSITS:
                    while inventory[at][2] <= k:
                        at += 1
                data.extend(vertex.pack(x, y, z, index, pid, at))
    return bytes(data)


def result_uri(path):
    """Build a read-only SQLite URI without treating Windows device paths as hosts."""
    value = path.absolute().as_posix() if not path.is_absolute() else path.as_posix()
    if value.startswith("//?/UNC/"):
        value = "//"+value[8:]
    elif value.startswith("//?/"):
        value = value[4:]
    if not value.startswith("/"):
        value = "/"+value
    return "file://"+quote(value, safe="/:")+"?mode=ro"


def read_result(path, key, frame=0, group=-1):
    """Read selected data without importing the tracking engine or opening OpenFOAM."""
    db = sqlite3.connect(result_uri(path), uri=True)
    try:
        def meta(name):
            return zlib.decompress(db.execute("SELECT value FROM metadata WHERE key=?", (name,)).fetchone()[0])
        if key in ("summary", "geometry"):
            return meta(key)
        summary = json.loads(meta("summary"))
        if key == "particles":
            return particle_csv(db, summary)
        if not 0 <= frame < len(summary["times"]) or not -1 <= group < len(summary["groups"]):
            raise ValueError("指定された時刻または粒径がありません。")
        if key == "trails":
            return trajectory_data(db, summary, group)
        chunks = []
        for i, g in enumerate(summary["groups"]):
            if group not in (-1, i):
                continue
            _, live, deposited, *_ = g["inventory"][frame]
            for at, n in ((frame, live), (DEPOSITS, deposited)):
                if n:
                    row = db.execute("SELECT data FROM points WHERE g=? AND frame=?", (i, at)).fetchone()
                    chunks.append(zlib.decompressobj().decompress(row[0], 56*n))
                    if len(chunks[-1]) != 56*n:
                        raise ValueError("位置データが不足しています。")
        return b"".join(chunks)
    finally:
        db.close()
