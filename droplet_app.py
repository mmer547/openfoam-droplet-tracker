"""Local GUI for particle tracking and offline analysis. Run with python or pvpython."""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
import traceback
import webbrowser
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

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


def worker(directory):
    from droplet_tracker.droplet_results import calculate
    config = json.loads((directory/"config.json").read_text(encoding="utf-8"))
    def send(**event):
        # pvpython buffers print() until exit, including calls with flush=True.
        os.write(1, ("@"+json.dumps(event)+"\n").encode("ascii"))

    def progress(group, t):
        send(group=group, time=t)
    try:
        calculate(config, directory/"result.sqlite", progress)
    except Exception as exc:
        traceback.print_exc()
        send(error=str(exc))
        return 1
    return 0


class Jobs:
    def __init__(self, folder):
        self.folder = folder
        self.lock = threading.Lock()
        self.status = {"state": "idle"}
        self.process = None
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

    def start(self, config):
        info = case_info(config["case"])
        config["case"] = info["case"]
        groups = prepare(resolve_gas(config, info["gas_properties"]))
        workers, cache = sampling_settings(config, groups)
        with self.placement_lock:
            self.placement = None
        with self.lock:
            if self.status["state"] in ("running", "stopping", "saving"):
                raise ValueError("計算中です。")
            self.folder.mkdir(parents=True, exist_ok=True)
            name = datetime.now().strftime("%Y%m%d-%H%M%S-%f")+".drops"
            self.started = time.monotonic()
            self.status = dict(state="running", time=config["start"], group=0, total=len(groups),
                               workers_used=workers, cache_used=cache, elapsed=0,
                               diameters=[g["diameter_um"] for g in groups], start=config["start"],
                               end=config["end"], name=name)
            threading.Thread(target=self.run, args=(config, name), daemon=False).start()
            return self.status.copy()

    def stop(self):
        with self.lock:
            if self.status["state"] == "running":
                self.status["state"] = "stopping"
                if self.process is not None:
                    self.process.terminate()
            return self.status.copy()

    def run(self, config, name):
        final = "failed"
        log = ""
        try:
            with tempfile.TemporaryDirectory(dir=self.folder) as temp:
                directory = Path(temp)
                (directory/"config.json").write_text(json.dumps(config), encoding="utf-8")
                command = [sys.executable]
                if Path(sys.executable).stem.lower() == "pvpython":
                    command.append("--disable-registry")
                command.extend([str(Path(__file__).resolve()), "--worker", temp])
                with self.lock:
                    if self.status["state"] == "stopping":
                        return
                    self.process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                                    env=dict(os.environ, PYTHONIOENCODING="utf-8"),
                                                    encoding="utf-8", errors="replace")
                with self.process as proc:
                    for line in proc.stdout:
                        if line.startswith("@{"):
                            with self.lock:
                                self.status.update(json.loads(line[1:]))
                        else:
                            log = (log+line)[-3000:]
                with self.lock:
                    if self.status["state"] != "stopping" and proc.returncode == 0:
                        (directory/"result.sqlite").rename(self.folder/name)
                        final = "done"
                        self.status["state"] = "saving"
        except Exception as exc:
            log += str(exc)
        finally:
            with self.lock:
                self.process = None
                if self.status["state"] == "stopping":
                    final = "cancelled"
                self.status.update(state=final, log=log, elapsed=time.monotonic()-self.started)


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def send_data(self, data, mime="application/json; charset=utf-8", code=200):
        if not isinstance(data, bytes):
            data = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
        self.send_response(code)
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
            data = json.loads(self.rfile.read(size))
            result = self.api(data)
            mime = {"/points": "application/octet-stream", "/trails": "application/octet-stream",
                    "/particles": "text/csv; charset=utf-8"}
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
            return dict(folder=str(jobs.folder), results=sorted(
                (p.name for p in jobs.folder.glob("*.drops") if p.is_file()), reverse=True))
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
        if self.path in ("/summary", "/geometry", "/points", "/trails", "/particles"):
            name = data["name"]
            if not re.fullmatch(r"[\w .()-]+\.drops", name) or Path(name).name != name:
                raise ValueError("結果名が不正です。")
            return read_result(jobs.folder/name, self.path[1:], data.get("frame", 0), data.get("group", -1))
        raise ValueError("Unknown request")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--results", type=Path, default=Path.cwd()/"droplet-results")
    parser.add_argument("--port", type=int, default=0)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()
    if args.worker:
        return worker(args.worker)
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
