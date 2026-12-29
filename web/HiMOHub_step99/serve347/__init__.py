"""Stream verified fixed tables through the standard HTTP negotiation and attachment helpers."""

from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qsl
from hashlib import sha256
import json
import agreement348 as api

D = Path(__file__).resolve().parent
MANIFEST = json.loads((D / "manifest.json").read_text())


@lru_cache(maxsize=4)
def verified(raw, rawstat, packet, packetstat):
    meta = MANIFEST[raw.name]
    for src, key in ((raw, "source"), (packet, "sha")):
        h = sha256()
        with src.open("rb") as f:
            for b in iter(lambda: f.read(131072), b""):
                h.update(b)
        if h.hexdigest() != meta[key]:
            raise ValueError("Data release mismatch")
    return packet


def stamp(path):
    s = path.stat()
    return s.st_size, s.st_mtime_ns, s.st_ctime_ns


def endpoint(h, u, quality):
    try:
        args = parse_qsl(u.query, strict_parsing=True, keep_blank_values=True, max_num_fields=2)
        if (
            u.path != api.PATH
            or u.fragment
            or len(args) != 2
            or set(dict(args)) != {"disease", "cell"}
        ):
            raise ValueError
        raw = api.download(**dict(args))
    except ValueError:
        return h.send(400, "Select one available disease and cell population.")
    zipped, plain = quality(h.headers)
    if not zipped and not plain:
        return h.send(406, "No accepted encoding.")
    path = raw
    if zipped:
        packet = D / (raw.name + ".gz")
        try:
            if packet.is_symlink():
                raise ValueError
            path = verified(raw, stamp(raw), packet, stamp(packet))
        except (OSError, KeyError, ValueError):
            if not plain:
                return h.send(503, "Compressed table unavailable.")
            zipped = False
    with path.open("rb") as f:
        h.send_response(200)
        h.attach(raw.name, api.MIME)
        h.send_header("Content-Length", str(path.stat().st_size))
        h.send_header("Vary", "Accept-Encoding")
        if zipped:
            h.send_header("Content-Encoding", "gzip")
        h.end_headers()
        try:
            for chunk in iter(lambda: f.read(131072), b""):
                h.wfile.write(chunk)
        except (BrokenPipeError, ConnectionResetError, TimeoutError):
            h.close_connection = True


def server_patch(src, once):
    point = "   if p=='/api/overlap141':"
    return once(
        src,
        point,
        "   if p=='/api/agreement348.tsv':\n    import serve347\n    return serve347.endpoint(self,u,quality252)\n"
        + point,
    )


def build(out):
    js = (D.parents[1] / "HiMOHub_step342/public/agent65.js").read_text()
    at = """            const grid=el(list,'section'"""
    assert js.count(at) == 1
    (out / "agent65.js").write_text(js.replace(at, (D / "button.js").read_text() + at))
