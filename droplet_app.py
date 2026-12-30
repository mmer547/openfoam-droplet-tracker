"""Local GUI for particle tracking and offline analysis. Run with python or pvpython."""
import argparse
import gzip
import json
import os
import re
import hashlib
import shlex
import sys
import tempfile
import threading
import time
import webbrowser
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from droplet_tracker import api as public, contracts, quality
from droplet_tracker.droplet_results import injection_groups, prepare, read_result, resolve_gas, sampling_settings
from droplet_tracker.gas_properties import gas_properties

ROOT = Path(__file__).resolve().parent
WEB = ROOT / "web"


def checked_defaults(data):
    # Only reusable form values belong here. Case paths, patches and fields stay local to a run.
    keys = ("engine", "mode", "wall", "inlet_interaction", "rho", "gas", "mu",
            "start", "end", "duration", "dt", "interval", "seed", "velocity", "gravity")
    settings = {k: data[k] for k in keys}
    for key in ("workers", "cell_cache_size", "integrator", "contact_path"):
        if key in data:
            settings[key] = data[key]
    settings["amount"] = data.get("amount")
    settings["restitution"] = data.get("restitution", 1)
    settings["tangential_damping"] = data.get("tangential_damping", 0)
    if data.get("track_all"):
        settings["track_all"] = data["track_all"]
    settings["rows"] = [dict(diameter=r["diameter"], count=r.get("count"), percent=r.get("percent"))
                        for r in data["rows"]]
    groups = prepare(settings, for_defaults=True)
    if settings.get("track_all"):
        for i, row in enumerate(settings["rows"]):
            row["count"] = groups[i]["count"] if groups else None
    return settings


def choose_case():
    if sys.platform == "win32":
        import ctypes as c
        from ctypes import wintypes as w
        class Dialog(c.Structure):
            _fields_ = [
                ("size", w.DWORD), ("owner", w.HWND), ("instance", w.HINSTANCE),
                ("filter", w.LPCWSTR), ("custom", w.LPWSTR), ("customSize", w.DWORD),
                ("index", w.DWORD), ("file", w.LPWSTR), ("length", w.DWORD),
                ("fileTitle", w.LPWSTR), ("titleLength", w.DWORD), ("initial", w.LPCWSTR),
                ("title", w.LPCWSTR), ("flags", w.DWORD), ("offset", w.WORD), ("extension", w.WORD),
                ("defaultExt", w.LPCWSTR), ("data", w.LPARAM), ("hook", c.c_void_p),
                ("template", w.LPCWSTR), ("reserved", c.c_void_p), ("r", w.DWORD), ("flagsEx", w.DWORD)]
        buf = c.create_unicode_buffer(32768)
        dialog = Dialog(size=c.sizeof(Dialog), filter="OpenFOAM\0*.foam\0\0", length=len(buf),
                        file=c.cast(buf, w.LPWSTR), title="ケースを選択", flags=0x1008)
        return buf.value if c.windll.comdlg32.GetOpenFileNameW(c.byref(dialog)) else ""
    from tkinter.filedialog import askopenfilename
    return askopenfilename(filetypes=[("OpenFOAM", "*.foam")])


def case_info(value):
    import gzip
    marker = Path(value).expanduser().resolve()
    if marker.suffix.lower() != ".foam" or not marker.is_file():
        raise ValueError("ケース内の .foam ファイルを選んでください。")
    path = marker.parent/"constant/polyMesh/boundary"
    if path.is_file():
        data = path.read_bytes()
    else:
        with gzip.open(str(path)+".gz", "rb") as stream:
            data = stream.read()
    body = re.sub(r"/\*.*?\*/|//[^\n]*", " ", data.decode("latin1"), flags=re.S)
    patches = []
    for name, fields in re.findall(r'([^\s(){};]+)\s*\{([^{}]*)\}', body):
        kind = re.search(r"(?:^|;)\s*type\s+(\w+)\s*;", fields)
        if kind and not re.search(r"\bnFaces\s+0\s*;", fields):
            patches.append([name.strip('"'), kind[1]])
    if not patches:
        raise ValueError("constant/polyMesh/boundary にパッチが見つかりません。")
    return {"case": str(marker), "patches": patches, "gas_properties": gas_properties(marker)}


def load_conditions(path):
    path = Path(path).resolve()
    if path.suffix.lower() != ".json":
        raise ValueError("要求の JSON ファイルを指定してください。")
    req = public.load_request(path)
    contracts.validate_shape(dict(req), contracts.schema("request"))
    if req["tool"] != contracts.TOOL or req["operation"] not in ("run", "validate"):
        raise ValueError("このツールの run または validate 要求を指定してください。")
    if path.name == "request.json" and (path.parent/"manifest.json").is_file():
        params = contracts.read(path.parent/"resolved_input.json")
    else:
        params = req["parameters"]
    p = contracts.normalize(params, req["operation"], req.base, generate=False)
    return dict(config=contracts.to_form(p), case_id=req["case_id"])


def result_path(folder, name):
    # Accept direct legacy results and a single run directory. Never trust report paths.
    if not re.fullmatch(r"[\w .()-]+(?:/result)?\.drops", name):
        raise ValueError("結果名が不正です。")
    path = folder/name
    if (path.resolve() != path.absolute() or not path.is_file() or
            not path.resolve().is_relative_to(folder.resolve())):
        raise ValueError("結果が見つかりません。")
    report = None
    if "/" in name or (name == "result.drops" and any((folder/f).exists() for f in ("report.json", "progress.json"))):
        report = contracts.read(path.parent/"report.json")
        contracts.validate_shape(report, contracts.schema("report"))
        if (report["tool"] != contracts.TOOL or report["operation"] != "run" or report["exit_code"] not in (0, 2)
                or not any(a == dict(role="result", path="result.drops") for a in report["artifacts"])):
            raise ValueError("完了した追跡結果ではありません。")
    return path, report


def catalog(folder):
    names = [p.name for p in folder.glob("*.drops")]
    names.extend(p.parent.name+"/result.drops" for p in folder.glob("*/report.json"))
    found = []
    for name in names:
        try:
            result_path(folder, name)
            found.append(name)
        except (OSError, ValueError):
            continue
    return sorted(found, reverse=True)


class Jobs:
    def __init__(self, folder):
        self.folder = folder
        self.lock = threading.Lock()
        self.status = {"state": "idle"}
        self.stop_event = threading.Event()
        self.placement_lock = threading.Lock()
        self.placement = None

    def placement_data(self, path, data):
        from droplet_tracker.injection import Placement
        marker = Path(data["case"]).expanduser().resolve()
        engine = data["engine"]
        # ThreadingHTTPServer can receive overlapping slice requests. A VTK reader
        # and its caches must only be accessed from one request at a time.
        with self.placement_lock:
            if (path == "/placement" or self.placement is None or
                    self.placement.flow.marker != marker or self.placement.engine != engine):
                case_info(str(marker))
                self.placement = None
                self.placement = Placement(marker, engine)
            if path == "/placement":
                return self.placement.geometry(data)
            if path == "/slice":
                return self.placement.slice(data)
            return self.placement.preview(data)

    def _save_json(self, path, settings):
        body = json.dumps(settings, allow_nan=False, indent=2)
        self.folder.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=self.folder) as temp:
            pending = Path(temp)/path.name
            pending.write_text(body, encoding="utf-8")
            pending.replace(path)

    def theme(self, data):
        path = self.folder/"theme.json"
        modes = ("auto", "light", "dark")
        with self.lock:
            if "theme" not in data:
                try:
                    saved = json.loads(path.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    return "dark"
                return saved if saved in modes else "dark"
            if data["theme"] not in modes:
                raise ValueError("配色を選択してください。")
            self._save_json(path, data["theme"])
            return data["theme"]

    def defaults(self, data):
        path = self.folder/"defaults.json"
        with self.lock:
            if "settings" not in data:
                try:
                    return checked_defaults(json.loads(path.read_text(encoding="utf-8")))
                except FileNotFoundError:
                    return None
                except (KeyError, TypeError, ValueError, OverflowError) as exc:
                    raise ValueError("デフォルトを読み込めません。条件を確認して保存し直してください。") from exc
            if data["settings"] is None:
                path.unlink(missing_ok=True)
                return None
            settings = checked_defaults(data["settings"])
            self._save_json(path, settings)
            return settings

    def request(self, config):
        """Freeze effective form values, keeping personal defaults out of requests."""
        parameters = contracts.from_form(config)
        p = contracts.normalize(parameters, "run", ROOT)
        groups = prepare(resolve_gas(contracts.to_form(p), gas_properties(Path(p["case_file"]))))
        run_id = "run-"+datetime.now().strftime("%Y%m%d-%H%M%S-%f")
        # Stable identity for repeat runs of the same conditions, including the resolved seed.
        body = json.dumps(p, sort_keys=True, ensure_ascii=False).encode()
        case_id = "case-"+hashlib.sha256(body).hexdigest()[:20]
        request = public.Request(dict(schema_version="1.0", tool=contracts.TOOL, case_id=case_id, run_id=run_id,
                                      operation="run", output_dir=str((self.folder/run_id).resolve()),
                                      parameters=dict(parameters, case_file=p["case_file"], seed=p["seed"])), ROOT)
        return request, groups

    def export_request(self, config, operation="run"):
        if operation not in ("validate", "run"):
            raise ValueError("検証用または計算用を指定してください。")
        request, _ = self.request(config)
        request["operation"] = operation
        self.folder.mkdir(parents=True, exist_ok=True)
        path = self.folder/(request["run_id"]+".json")
        with path.open("x", encoding="utf-8") as stream:
            json.dump(request, stream, ensure_ascii=False, indent=2, allow_nan=False)
        args = [sys.executable]
        if Path(sys.executable).stem.lower() == "pvpython":
            args.append("--disable-registry")
        args.extend(["-m", "droplet_tracker", operation, str(path.resolve()), "--json"])
        if sys.platform == "win32":
            def quote(s):
                return "'"+str(s).replace("'", "''")+"'"
            command = ("Push-Location -LiteralPath "+quote(ROOT)+"\ntry { & "+" ".join(map(quote, args))+
                       " } finally { Pop-Location }")
        else:
            command = "(cd "+shlex.quote(str(ROOT))+" && "+shlex.join(args)+")"
        return dict(path=str(path.resolve()), command=command, seed=request["parameters"]["seed"])

    def start(self, config):
        request, groups = self.request(config)
        workers, cache = sampling_settings(config, groups)
        with self.placement_lock:
            self.placement = None
        with self.lock:
            if self.status["state"] in ("running", "stopping", "saving"):
                raise ValueError("計算中です。")
            self.stop_event = threading.Event()
            self.started = time.monotonic()
            self.status = dict(state="running", time=config["start"], group=0, total=len(groups),
                               workers_used=workers, cache_used=cache, elapsed=0,
                               diameters=[g["diameter_um"] for g in groups], start=config["start"],
                               end=config["end"], name=request["run_id"]+"/result.drops")
            threading.Thread(target=self.run, args=(request,), daemon=False).start()
            return self.status.copy()

    def stop(self):
        with self.lock:
            if self.status["state"] == "running":
                self.status["state"] = "stopping"
                self.stop_event.set()
            return self.status.copy()

    def progress(self, body):
        monitors = body["monitors"]
        with self.lock:
            self.status["stage"] = body["stage"]
            if "time_s" in monitors:
                self.status.update(group=monitors["group"]["value"], time=monitors["time_s"]["value"])
            if body["stage"] in ("saving", "completed", "failed", "cancelled", "rejected"):
                self.status["state"] = "saving"

    def run(self, request):
        final, log = "failed", ""
        try:
            result = public.run(request, cancel=self.stop_event, progress=self.progress, invocation="gui")
            if result.exit_code in (0, 2):
                final = "done"
            elif result.exit_code == 130:
                final = "cancelled"
            if result.directory and (result.directory/"run.log").is_file():
                with (result.directory/"run.log").open("rb") as stream:
                    stream.seek(max(0, stream.seek(0, 2)-3000))
                    log = stream.read().decode("utf-8", errors="replace")
            if result.document.get("errors"):
                error = result.document["errors"][0]
                with self.lock:
                    self.status["error"] = f"{error['message']} {error['hint']}"
        except Exception as exc:
            log += str(exc)
        finally:
            with self.lock:
                self.status.update(state=final, log=log, elapsed=time.monotonic()-self.started)


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def send_data(self, data, mime="application/json; charset=utf-8", code=200):
        if not isinstance(data, bytes):
            data = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
        compress = (self.path == "/geometry" and code == 200 and len(data) >= 65536
                    and "gzip" in self.headers.get("Accept-Encoding", "").lower().replace(" ", "").split(","))
        if compress:
            data = gzip.compress(data, compresslevel=1)
        self.send_response(code)
        if compress:
            self.send_header("Content-Encoding", "gzip")
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'self' 'unsafe-inline'; "
                         "frame-ancestors 'none'; base-uri 'none'; object-src 'none'; img-src 'self' data: blob:")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        path = self.path.partition("?")[0]
        if path == "/":
            path = "/index.html"
        if path not in ("/index.html", "/app.js", "/app.css", "/viewer.js", "/analysis.js",
                        "/placement.js", "/placement.css", "/sources.js", "/sources.css"):
            return self.send_error(404)
        file = WEB/path[1:]
        mime = {".html":"text/html", ".js":"text/javascript", ".css":"text/css"}[file.suffix]
        body = file.read_bytes()
        if path == "/index.html":
            # Apply the saved palette on first paint, even when the server port changes.
            theme = self.server.jobs.theme({})
            body = body.replace(b'data-theme="dark"', f'data-theme="{theme}"'.encode("ascii"), 1)
        self.send_data(body, mime+"; charset=utf-8")

    def do_POST(self):
        if (self.headers.get("Host") != self.server.host or
                self.headers.get("Origin", self.server.origin) != self.server.origin or
                self.headers.get_content_type() != "application/json"):
            return self.send_error(403)
        try:
            size = int(self.headers["Content-Length"])
            if not 0 < size < 1_000_000:
                raise ValueError("リクエストサイズが不正です。")
            data = contracts.loads(self.rfile.read(size).decode("utf-8"))
            result = self.api(data)
            mime = {"/points": "application/octet-stream", "/trails": "application/octet-stream",
                    "/particles": "text/csv; charset=utf-8", "/inventory": "text/csv; charset=utf-8"}
            self.send_data(result, mime.get(self.path, "application/json; charset=utf-8"))
        except (ConnectionAbortedError, ConnectionResetError, BrokenPipeError):
            pass
        except Exception as exc:
            self.send_data({"error": str(exc)}, code=400)

    def api(self, data):
        jobs = self.server.jobs
        if self.path == "/drop-counts":
            return injection_groups(dict(data, track_all=True))
        if self.path == "/defaults":
            return jobs.defaults(data)
        if self.path == "/theme":
            return jobs.theme(data)
        if self.path == "/list":
            return dict(folder=str(jobs.folder), results=catalog(jobs.folder))
        if self.path == "/export":
            return jobs.export_request(data["config"], data["operation"])
        if self.path == "/import":
            return load_conditions(data["path"])
        if self.path == "/plan":
            return injection_groups(data)
        if self.path == "/balance":
            path, _ = result_path(jobs.folder, data["name"])
            s = public.read_result(path)
            return quality.balances(s, data["frame"], data["group"])
        if self.path == "/choose":
            return dict(path=choose_case())
        if self.path == "/case":
            return case_info(data["case"])
        if self.path in ("/placement", "/slice", "/preview"):
            return jobs.placement_data(self.path, data)
        if self.path == "/start":
            return jobs.start(data)
        if self.path == "/stop":
            return jobs.stop()
        if self.path == "/status":
            with jobs.lock:
                if jobs.status["state"] in ("running", "stopping", "saving"):
                    jobs.status["elapsed"] = time.monotonic()-jobs.started
                return jobs.status.copy()
        if self.path in ("/summary", "/geometry", "/points", "/trails", "/particles", "/inventory"):
            path, report = result_path(jobs.folder, data["name"])
            if self.path == "/summary":
                reasons = {}
                if report and (path.parent/"manifest.json").is_file():
                    manifest = contracts.read(path.parent/"manifest.json")
                    if manifest.get("run_id") == report["run_id"]:
                        reasons = dict.fromkeys(c["reason"] for c in manifest["changes"])
                return dict(public.read_result(path), report=report, changeReason="、".join(reasons), savedName=data["name"])
            if self.path == "/geometry":
                return read_result(path, "geometry")
            return public.read_result(path, self.path[1:], data.get("frame", 0), data.get("group", -1))
        raise ValueError("Unknown request")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path.cwd()/"droplet-results")
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        server.jobs = Jobs(args.results.resolve())
        server.host = f"127.0.0.1:{server.server_port}"
        server.origin = "http://"+server.host
        os.write(1, (server.origin+"\n").encode("ascii"))
        if not args.no_browser:
            webbrowser.open(server.origin)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            server.jobs.stop()


if __name__ == "__main__":
    sys.exit(main())
