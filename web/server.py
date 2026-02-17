#!/usr/bin/env python3

import http.server
import json
import os
import subprocess
import signal
import sys
from urllib.parse import urlparse, parse_qs

PORT = 8080
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAYTRACER_BIN = os.path.join(PROJECT_ROOT, "build", "atom_raytracer")
WEB_DIR = os.path.dirname(os.path.abspath(__file__))

# Track the raytracer subprocess so we can kill it on re-launch
raytracer_proc = None


class AtomHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=WEB_DIR, **kwargs)

    def do_POST(self):
        global raytracer_proc

        if self.path.startswith("/launch-raytracer"):
            # Parse quantum numbers from query string or body
            content_length = int(self.headers.get("Content-Length", 0))
            body = self.rfile.read(content_length).decode("utf-8") if content_length > 0 else ""

            try:
                params = json.loads(body) if body else {}
            except json.JSONDecodeError:
                params = {}

            qn_n = str(int(params.get("n", 3)))
            qn_l = str(int(params.get("l", 1)))
            qn_m = str(int(params.get("m", 1)))
            qn_N = str(int(params.get("N", 10000)))

            # Kill existing raytracer if running
            if raytracer_proc and raytracer_proc.poll() is None:
                try:
                    raytracer_proc.terminate()
                    raytracer_proc.wait(timeout=3)
                except Exception:
                    try:
                        raytracer_proc.kill()
                    except Exception:
                        pass

            # Launch the native raytracer
            if not os.path.isfile(RAYTRACER_BIN):
                self.send_response(500)
                self.send_header("Content-Type", "application/json")
                self.send_header("Access-Control-Allow-Origin", "*")
                self.end_headers()
                self.wfile.write(json.dumps({"error": "Raytracer binary not found"}).encode())
                return

            try:
                raytracer_proc = subprocess.Popen(
                    [RAYTRACER_BIN, qn_n, qn_l, qn_m, qn_N],
                    cwd=PROJECT_ROOT
                )
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Access-Control-Allow-Origin", "*")
                self.end_headers()
                self.wfile.write(json.dumps({
                    "status": "launched",
                    "pid": raytracer_proc.pid,
                    "n": int(qn_n), "l": int(qn_l), "m": int(qn_m), "N": int(qn_N)
                }).encode())
            except Exception as e:
                self.send_response(500)
                self.send_header("Content-Type", "application/json")
                self.send_header("Access-Control-Allow-Origin", "*")
                self.end_headers()
                self.wfile.write(json.dumps({"error": str(e)}).encode())

        elif self.path.startswith("/kill-raytracer"):
            if raytracer_proc and raytracer_proc.poll() is None:
                try:
                    raytracer_proc.terminate()
                    raytracer_proc.wait(timeout=3)
                except Exception:
                    try:
                        raytracer_proc.kill()
                    except Exception:
                        pass
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Access-Control-Allow-Origin", "*")
            self.end_headers()
            self.wfile.write(json.dumps({"status": "killed"}).encode())
        else:
            self.send_response(404)
            self.end_headers()

    def do_OPTIONS(self):
        self.send_response(200)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()

    def log_message(self, format, *args):
        # Quieter logging
        if "launch-raytracer" in str(args) or "kill-raytracer" in str(args):
            print(f"[server] {args[0]}")


def cleanup(signum=None, frame=None):
    global raytracer_proc
    if raytracer_proc and raytracer_proc.poll() is None:
        raytracer_proc.terminate()
    sys.exit(0)


if __name__ == "__main__":
    signal.signal(signal.SIGINT, cleanup)
    signal.signal(signal.SIGTERM, cleanup)

    server = http.server.HTTPServer(("", PORT), AtomHandler)
    print(f"Atom server running at http://localhost:{PORT}")
    print(f"Raytracer binary: {RAYTRACER_BIN}")
    print(f"Serving files from: {WEB_DIR}")
    server.serve_forever()
