"""Loopback mapping endpoint. Only a raw, explicit same-origin request opens the reader."""

from pathlib import Path
import sys, os, re, tempfile, threading, subprocess, json

HERE = Path(__file__).resolve().parent
PY = Path(os.getenv("HIMO_MAPPING_PY", sys.executable))
SLOTS = threading.BoundedSemaphore(2)
MAX = 128 * 1024**2


def run(p):
    env = dict(
        PATH="/usr/bin:/bin",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        HDF5_PLUGIN_PATH="/nonexistent",
        HDF5_PLUGIN_PRELOAD="::",
        LC_ALL="C.UTF-8",
    )
    out = subprocess.run(
        [str(PY), "-I", "-B", str(HERE / "worker51.py"), str(p)],
        env=env,
        cwd=HERE,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        timeout=255,
    )
    if out.returncode != 0 or not out.stdout.startswith(b"{"):
        raise RuntimeError("reader")
    return out.stdout


def send(req, status, body, media="application/json"):
    if isinstance(body, str):
        body = json.dumps({"error": body}).encode()
    req.send_response(status)
    req.send_header("Content-Type", media)
    req.send_header("Cache-Control", "no-store")
    req.send_header("X-Content-Type-Options", "nosniff")
    req.send_header("Referrer-Policy", "no-referrer")
    req.send_header(
        "Content-Security-Policy",
        "default-src 'none'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; script-src 'self'; connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'",
    )
    req.send_header("Content-Length", str(len(body)))
    req.end_headers()
    req.wfile.write(body)


def upload(req):
    req.close_connection = True
    h = req.headers
    if h.get("Origin") != "http://" + h["Host"] or h.get("X-HiMOHub-Consent") != "map-deidentified":
        return send(req, 403, "Choose a de-identified file on the reference mapping page.")
    ext = h.get("X-HiMOHub-Format", "")
    if (
        ext not in {"h5ad", "h5seurat", "h5", "zip"}
        or h.get_content_type() != "application/octet-stream"
    ):
        return send(req, 415, "Choose H5AD, h5Seurat, 10x H5 or a zipped 10x matrix.")
    if (
        h.get("Transfer-Encoding")
        or h.get("Content-Encoding")
        or len(h.get_all("Content-Length", [])) != 1
        or not re.fullmatch(r"[0-9]{1,10}", h.get("Content-Length", ""))
    ):
        return send(req, 400, "Invalid upload length.")
    n = int(h["Content-Length"])
    if not 0 < n <= MAX:
        return send(req, 413, "Select a nonempty file up to 128 MiB.")
    if not SLOTS.acquire(False):
        return send(req, 429, "Both mapping slots are in use. Please retry shortly.")
    try:
        req.connection.settimeout(60)
        with tempfile.TemporaryDirectory(prefix="himomap51-", dir="/tmp") as tmp:
            path = Path(tmp) / ("query." + ext)
            with path.open("xb") as f:
                while n > 0:
                    chunk = req.rfile.read(min(n, 2**20))
                    if not chunk:
                        return send(req, 400, "Incomplete upload.")
                    f.write(chunk)
                    n -= len(chunk)
            data = run(path)
        return send(req, 422 if data.startswith(b'{"error":') else 200, data)
    except subprocess.TimeoutExpired:
        return send(req, 408, "Time limit reached. Map a smaller subset.")
    except (BrokenPipeError, TimeoutError, ConnectionResetError):
        pass
    except RuntimeError:
        return send(
            req, 422, "Mapping failed. Check file structure and size or try a smaller subset."
        )
    except OSError:
        return send(req, 503, "The mapping service is unavailable.")
    finally:
        SLOTS.release()
