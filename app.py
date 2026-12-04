#!/usr/bin/env python3
"""
Plant MS/MS Local Web App
=========================
A 100% local, user-only desktop web interface bound strictly to 127.0.0.1.
All .raw, .mzML, and spectral library files stay strictly on the user's computer.

Usage:
    python3 app.py
    python3 app.py --port 8765 --no-browser
"""

from __future__ import annotations

import argparse
import copy
import dataclasses
import json
import os
import platform
import socket
import subprocess
import sys
import threading
import time
import urllib.parse
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(__file__).resolve().parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from plant_ms import __version__
from plant_ms.pipeline import (
    DEFAULT_CONFIG,
    PipelineResult,
    detect_environment,
    discover_inputs,
    execute_pipeline,
    load_config,
    resolve_path,
)

WEB_DIR = REPO_ROOT / "plant_ms" / "web"
UPLOAD_TARGETS = {
    "raw": REPO_ROOT / "data" / "raw",
    "blanks": REPO_ROOT / "data" / "blanks",
    "libraries": REPO_ROOT / "libraries",
}


class AppState:
    """Thread-safe state for background pipeline execution and latest results."""

    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.status: str = "idle"  # idle | running | done | error
        self.error: Optional[str] = None
        self.logs: List[str] = []
        self.started_at: Optional[float] = None
        self.finished_at: Optional[float] = None
        self.progress: Optional[Dict[str, Any]] = None
        self.result: Optional[PipelineResult] = None
        self.env_cache: Dict[str, Any] = detect_environment()

    def set_progress(self, info: Dict[str, Any]) -> None:
        with self.lock:
            self.progress = dict(info)

    def append_log(self, message: str) -> None:
        ts = time.strftime("%H:%M:%S")
        with self.lock:
            self.logs.append(f"[{ts}] {message}")
            if len(self.logs) > 2000:
                self.logs = self.logs[-2000:]

    def start_run(self, payload: Dict[str, Any]) -> bool:
        with self.lock:
            if self.status == "running":
                return False
            self.status = "running"
            self.error = None
            self.logs = []
            self.progress = {"stage": "Starting", "done": 0, "total": 0, "remaining": 0, "percent": 0.0, "label": ""}
            self.started_at = time.time()
            self.finished_at = None

        thread = threading.Thread(target=self._run_worker, args=(payload,), daemon=True)
        thread.start()
        return True

    def _run_worker(self, payload: Dict[str, Any]) -> None:
        try:
            cfg = _build_config_from_payload(payload)
            sample_filter = str(payload.get("sample_filter") or "").strip() or None
            raw_limit = payload.get("limit")
            limit = int(raw_limit) if raw_limit not in (None, "", 0, "0") else None
            skip_convert = bool(payload.get("skip_convert", False))
            manifest_only = bool(payload.get("manifest_only", False))

            res = execute_pipeline(
                cfg,
                REPO_ROOT,
                sample_filter=sample_filter,
                limit=limit,
                skip_convert=skip_convert,
                manifest_only=manifest_only,
                emit=self.append_log,
                progress_cb=self.set_progress,
            )
            with self.lock:
                self.result = res
                self.progress = {
                    "stage": "Done",
                    "done": res.summary.get("samples_processed", 0),
                    "total": res.summary.get("samples_processed", 0),
                    "remaining": 0,
                    "percent": 100.0,
                    "label": "Complete",
                }
                self.status = "done"
                self.finished_at = time.time()
        except Exception as exc:
            self.append_log(f"[ERROR] {exc}")
            with self.lock:
                self.error = str(exc)
                self.status = "error"
                self.finished_at = time.time()


STATE = AppState()


def _build_config_from_payload(payload: Dict[str, Any]) -> Dict[str, Any]:
    cfg_file = REPO_ROOT / "config.yaml"
    if not cfg_file.is_file():
        cfg_file = REPO_ROOT / "config.example.yaml"
    cfg = load_config(cfg_file)

    raw_dir = str(payload.get("raw_dir") or "data/raw").strip()
    blanks_dir = str(payload.get("blanks_dir") or "data/blanks").strip()
    library_path = str(payload.get("library_path") or "libraries").strip()
    results_dir = str(payload.get("results_dir") or "results").strip()

    cfg["paths"]["raw_dirs"] = [d.strip() for d in raw_dir.splitlines() if d.strip()] or ["data/raw"]
    cfg["paths"]["blanks_dir"] = blanks_dir
    cfg["paths"]["reference_library"] = library_path
    cfg["paths"]["results_dir"] = results_dir
    cfg["paths"]["scan_recursive"] = bool(payload.get("scan_recursive", True))

    cfg["acquisition"]["polarity"] = str(payload.get("polarity") or "both").lower()

    cfg["waters_lockmass"]["enabled"] = bool(payload.get("lockmass_enabled", True))
    if payload.get("lockmass_pos_mz"):
        cfg["waters_lockmass"]["positive_mz"] = float(payload["lockmass_pos_mz"])
    if payload.get("lockmass_neg_mz"):
        cfg["waters_lockmass"]["negative_mz"] = float(payload["lockmass_neg_mz"])

    cfg["blank_subtraction"]["enabled"] = bool(payload.get("blank_enabled", True))
    if payload.get("blank_fold_change"):
        cfg["blank_subtraction"]["sample_to_blank_fold_change"] = float(payload["blank_fold_change"])

    cfg["preprocessing"]["deduplicate_features"] = bool(payload.get("deduplicate", True))
    if payload.get("min_peaks"):
        cfg["preprocessing"]["min_peaks"] = int(payload["min_peaks"])

    cfg["matching"]["metric"] = str(payload.get("metric") or "modified_cosine").lower()
    if payload.get("min_cosine_score") is not None:
        cfg["matching"]["min_cosine_score"] = float(payload["min_cosine_score"])
    if payload.get("min_matched_peaks") is not None:
        cfg["matching"]["min_matched_peaks"] = int(payload["min_matched_peaks"])
    if payload.get("precursor_ppm") is not None:
        cfg["matching"]["precursor_mz_tolerance_ppm"] = float(payload["precursor_ppm"])
    if payload.get("fragment_da") is not None:
        cfg["matching"]["fragment_mz_tolerance_da"] = float(payload["fragment_da"])
    if payload.get("max_mirror_plots") is not None:
        cfg["matching"]["max_mirror_plots"] = int(payload["max_mirror_plots"])

    return cfg


def _pick_folder_native(prompt: str = "Select folder") -> Optional[str]:
    """Open a local OS folder chooser dialog (macOS osascript, or tkinter fallback)."""
    system = platform.system()
    if system == "Darwin":
        safe_prompt = prompt.replace('"', "'")
        script = f'POSIX path of (choose folder with prompt "{safe_prompt}")'
        try:
            out = subprocess.check_output(
                ["osascript", "-e", script], stderr=subprocess.DEVNULL, timeout=120
            )
            chosen = out.decode("utf-8", errors="ignore").strip()
            return chosen.rstrip("/") if chosen else None
        except Exception:
            return None

    try:
        import tkinter as tk
        from tkinter import filedialog

        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        chosen = filedialog.askdirectory(title=prompt)
        root.destroy()
        return chosen or None
    except Exception:
        return None


def _scan_workspace(payload: Dict[str, Any]) -> Dict[str, Any]:
    cfg = _build_config_from_payload(payload)
    paths_cfg = cfg["paths"]
    raw_dirs = [resolve_path(REPO_ROOT, d) for d in paths_cfg["raw_dirs"]]
    blanks_dir = resolve_path(REPO_ROOT, paths_cfg["blanks_dir"])
    mzml_dir = resolve_path(REPO_ROOT, paths_cfg["mzml_dir"])
    lib_path = resolve_path(REPO_ROOT, paths_cfg["reference_library"])
    recursive = bool(paths_cfg.get("scan_recursive", True))
    sample_filter = str(payload.get("sample_filter") or "").strip() or None

    samples = discover_inputs(raw_dirs, mzml_dir, recursive=recursive, is_blank=False, sample_filter=sample_filter)
    blanks = discover_inputs([blanks_dir], mzml_dir / "blanks", recursive=recursive, is_blank=True)

    vendors: Dict[str, int] = {}
    ready_mzml = 0
    for s in samples:
        vendors[s.vendor] = vendors.get(s.vendor, 0) + 1
        if s.mzml_path and s.mzml_path.is_file():
            ready_mzml += 1

    lib_files: List[Dict[str, Any]] = []
    if lib_path.is_file() and lib_path.suffix.lower() in (".mgf", ".msp"):
        lib_files.append({"name": lib_path.name, "size_mb": round(lib_path.stat().st_size / 1e6, 2)})
    else:
        lib_dir = lib_path if lib_path.is_dir() else lib_path.parent
        if lib_dir.is_dir():
            for p in sorted(lib_dir.iterdir()):
                if p.is_file() and p.suffix.lower() in (".mgf", ".msp"):
                    lib_files.append({"name": p.name, "size_mb": round(p.stat().st_size / 1e6, 2)})

    return {
        "samples_total": len(samples),
        "samples_with_mzml": ready_mzml,
        "blanks_total": len(blanks),
        "vendors": vendors,
        "libraries": lib_files,
        "sample_preview": [
            {
                "sample_id": s.sample_id,
                "vendor": s.vendor,
                "species": s.species,
                "has_mzml": bool(s.mzml_path and s.mzml_path.is_file()),
            }
            for s in samples[:50]
        ],
    }


class LocalAppHandler(BaseHTTPRequestHandler):
    server_version = f"PlantMSApp/{__version__}"

    def log_message(self, fmt: str, *args: Any) -> None:
        # Keep terminal output quiet unless debugging
        pass

    def _send_json(self, obj: Any, status: int = HTTPStatus.OK) -> None:
        body = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _read_json(self) -> Dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0") or "0")
        if length <= 0:
            return {}
        raw = self.rfile.read(length)
        return json.loads(raw.decode("utf-8"))

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        qs = urllib.parse.parse_qs(parsed.query)

        if path in ("/", "/index.html"):
            html_file = WEB_DIR / "index.html"
            data = html_file.read_bytes()
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        if path == "/api/status":
            with STATE.lock:
                elapsed = None
                if STATE.started_at is not None:
                    end_t = STATE.finished_at or time.time()
                    elapsed = round(end_t - STATE.started_at, 2)
                summary = STATE.result.summary if STATE.result else None
                resp = {
                    "version": __version__,
                    "repo_root": str(REPO_ROOT),
                    "environment": STATE.env_cache,
                    "status": STATE.status,
                    "error": STATE.error,
                    "elapsed_sec": elapsed,
                    "progress": STATE.progress,
                    "logs": list(STATE.logs),
                    "summary": summary,
                    "defaults": {
                        "raw_dir": "data/raw",
                        "blanks_dir": "data/blanks",
                        "library_path": "libraries",
                        "results_dir": "results",
                    },
                }
            self._send_json(resp)
            return

        if path == "/api/results":
            with STATE.lock:
                res = STATE.result
            if res is None:
                self._send_json({"ready": False, "summary": None, "hits": [], "output_files": {}})
                return
            hits_payload = [
                {
                    "feature_id": h.feature_id,
                    "sample_id": h.sample_id,
                    "family": h.family,
                    "species": h.species,
                    "polarity": h.polarity,
                    "rank": h.rank,
                    "compound_name": h.compound_name,
                    "adduct": h.adduct,
                    "formula": h.formula,
                    "inchikey": h.inchikey,
                    "smiles": h.smiles,
                    "cosine_score": round(h.cosine_score, 4),
                    "matched_peaks": h.matched_peaks,
                    "query_precursor_mz": round(h.query_precursor_mz, 5),
                    "library_precursor_mz": round(h.library_precursor_mz, 5),
                    "precursor_ppm_error": round(h.precursor_ppm_error, 2),
                    "rt_min": round(h.rt_sec / 60.0, 2),
                    "precursor_intensity": round(h.precursor_intensity, 1),
                    "library_id": h.library_id,
                    "library_source": h.library_source,
                }
                for h in res.hits[:2000]
            ]
            self._send_json(
                {
                    "ready": True,
                    "summary": res.summary,
                    "hits": hits_payload,
                    "total_hits_available": len(res.hits),
                    "output_files": res.output_files,
                }
            )
            return

        if path == "/api/mirror":
            feature_id = (qs.get("feature_id") or [""])[0]
            library_id = (qs.get("library_id") or [""])[0]
            with STATE.lock:
                res = STATE.result
            if res is None:
                self._send_json({"error": "No analysis results loaded."}, HTTPStatus.NOT_FOUND)
                return
            q = res.query_by_id.get(feature_id)
            r = res.lib_by_id.get(library_id)
            if q is None or r is None:
                self._send_json({"error": "Spectrum pair not found."}, HTTPStatus.NOT_FOUND)
                return
            frag_tol = float(res.summary.get("fragment_mz_tolerance_da", 0.02))
            matched_q = []
            matched_r = []
            for qi, qm in enumerate(q.mzs):
                if any(abs(qm - rm) <= frag_tol for rm in r.mzs):
                    matched_q.append(qi)
            for ri, rm in enumerate(r.mzs):
                if any(abs(qm - rm) <= frag_tol for qm in q.mzs):
                    matched_r.append(ri)

            self._send_json(
                {
                    "feature_id": q.feature_id,
                    "sample_id": q.sample_id,
                    "species": q.species,
                    "polarity": q.polarity,
                    "query_precursor_mz": q.precursor_mz,
                    "rt_min": round(q.rt_sec / 60.0, 2),
                    "library_id": r.spectrum_id,
                    "compound_name": r.name,
                    "formula": r.formula,
                    "adduct": r.adduct,
                    "library_precursor_mz": r.precursor_mz,
                    "query_peaks": list(zip(q.mzs, q.intensities)),
                    "library_peaks": list(zip(r.mzs, r.intensities)),
                    "matched_query_indices": matched_q,
                    "matched_library_indices": matched_r,
                }
            )
            return

        if path == "/api/report":
            with STATE.lock:
                res = STATE.result
            report_path = Path(res.output_files["report"]) if (res and "report" in res.output_files) else (REPO_ROOT / "results" / "report" / "identification_report.html")
            if not report_path.is_file():
                self._send_json({"error": "HTML report not generated yet. Run the pipeline first."}, HTTPStatus.NOT_FOUND)
                return
            data = report_path.read_bytes()
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)
            return

        if path == "/api/download":
            key = (qs.get("file") or [""])[0]
            with STATE.lock:
                res = STATE.result
            if res is None or key not in res.output_files:
                self._send_json({"error": "File not available yet."}, HTTPStatus.NOT_FOUND)
                return
            fpath = Path(res.output_files[key])
            if not fpath.is_file():
                self._send_json({"error": "File not found on disk."}, HTTPStatus.NOT_FOUND)
                return
            size = fpath.stat().st_size
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Content-Disposition", f'attachment; filename="{fpath.name}"')
            self.send_header("Content-Length", str(size))
            self.end_headers()
            with fpath.open("rb") as fh:
                while True:
                    chunk = fh.read(65536)
                    if not chunk:
                        break
                    self.wfile.write(chunk)
            return

        self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        qs = urllib.parse.parse_qs(parsed.query)

        if path == "/api/browse":
            payload = self._read_json()
            prompt = str(payload.get("prompt") or "Select local folder")
            chosen = _pick_folder_native(prompt)
            self._send_json({"path": chosen})
            return

        if path == "/api/scan":
            try:
                payload = self._read_json()
                self._send_json(_scan_workspace(payload))
            except Exception as exc:
                self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            return

        if path == "/api/upload":
            target_key = (qs.get("target") or ["raw"])[0]
            raw_name = (qs.get("filename") or [""])[0]
            if target_key not in UPLOAD_TARGETS:
                self._send_json({"error": "Invalid upload target."}, HTTPStatus.BAD_REQUEST)
                return
            safe_name = Path(raw_name).name
            if not safe_name or safe_name.startswith("."):
                self._send_json({"error": "Invalid filename."}, HTTPStatus.BAD_REQUEST)
                return
            ext = Path(safe_name).suffix.lower()
            allowed = {
                "raw": {".mzml", ".raw"},
                "blanks": {".mzml", ".raw"},
                "libraries": {".mgf", ".msp"},
            }[target_key]
            if ext not in allowed:
                self._send_json(
                    {"error": f"Unsupported extension '{ext}' for {target_key}. Allowed: {sorted(allowed)}"},
                    HTTPStatus.BAD_REQUEST,
                )
                return

            dest_dir = UPLOAD_TARGETS[target_key]
            dest_dir.mkdir(parents=True, exist_ok=True)
            dest_path = dest_dir / safe_name
            length = int(self.headers.get("Content-Length", "0") or "0")
            remaining = length
            with dest_path.open("wb") as out:
                while remaining > 0:
                    chunk = self.rfile.read(min(65536, remaining))
                    if not chunk:
                        break
                    out.write(chunk)
                    remaining -= len(chunk)
            self._send_json(
                {
                    "ok": True,
                    "filename": safe_name,
                    "saved_to": str(dest_path),
                    "size_mb": round(dest_path.stat().st_size / 1e6, 2),
                }
            )
            return

        if path == "/api/run":
            try:
                payload = self._read_json()
                started = STATE.start_run(payload)
                if not started:
                    self._send_json({"error": "A run is already in progress."}, HTTPStatus.CONFLICT)
                    return
                self._send_json({"ok": True, "status": "running"})
            except Exception as exc:
                self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
            return

        self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)


def _find_open_port(host: str, preferred: int) -> int:
    for port in range(preferred, preferred + 25):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            try:
                s.bind((host, port))
                return port
            except OSError:
                continue
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Launch the local Plant MS/MS Metabolomics Web App.")
    parser.add_argument("--port", type=int, default=8765, help="Preferred local port (default: 8765)")
    parser.add_argument("--no-browser", action="store_true", help="Do not auto-open the web browser")
    args = parser.parse_args(argv)

    host = "127.0.0.1"  # Strictly loopback — user-only local app
    port = _find_open_port(host, args.port)
    server = ThreadingHTTPServer((host, port), LocalAppHandler)
    actual_port = server.server_address[1]
    url = f"http://{host}:{actual_port}"

    print("=" * 64)
    print(f"  Plant MS/MS Metabolomics App v{__version__} (100% Local)")
    print(f"  URL: {url}")
    print("  Press Ctrl+C to stop.")
    print("=" * 64)

    if not args.no_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down local server.")
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
