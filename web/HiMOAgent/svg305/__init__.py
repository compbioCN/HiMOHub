"""Negotiate only a public S30 spatially variable gene ranking, never an image."""

from collections import OrderedDict
from threading import Lock
import gzip
import json

# Only compressed, successful tables from the current public catalogue.
SLOTS = 6
MAX_PACKED = 768 * 1024
MAX_RAW = 4 * 1024 * 1024
_tables = OrderedDict()
_lock = Lock()


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_mtime_ns, stat.st_size


def _key(sp, path, meta):
    return (sp, meta["id"], meta["svg"], _stamp(path / "genes.npy"), _stamp(path / "svg.npz"))


def payload(sp, d, can_gzip, can_identity, pack):
    """Called within the original S30 throttle after the exact route/selector check."""
    if not can_gzip and not can_identity:
        return None, False
    path, meta = sp.get_id(d)
    key = _key(sp, path, meta)
    with _lock:
        hit = _tables.get(key)
        if hit is not None:
            _tables.move_to_end(key)
    if hit is not None:
        return (hit, True) if can_gzip else (gzip.decompress(hit), False)

    # Keep Handler29.js serialization byte-for-byte. Never cache rows, headers
    # or requests, or change a public table's order or precision.
    data = sp.query(d)
    raw = json.dumps(data, ensure_ascii=False, allow_nan=False).encode("utf-8")
    body, used = pack(raw, can_gzip, can_identity)
    if (
        used
        and len(body) <= MAX_PACKED
        and 2048 <= len(raw) <= MAX_RAW
        and len(body) * 10 <= len(raw) * 9
        and len(data["rows"]) == meta["svg"]
        and _key(sp, path, meta) == key
    ):
        with _lock:
            _tables[key] = body
            _tables.move_to_end(key)
            while len(_tables) > SLOTS:
                _tables.popitem(last=False)
    return body, used


def reply(h, sp, d, quality, pack):
    body, used = payload(sp, d, *quality(h.headers), pack)
    h.send_response(406 if body is None else 200)
    if body is None:
        body = b""
    h.send_header("Content-Type", "application/json;charset=utf-8")
    h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Referrer-Policy", "no-referrer")
    h.send_header("Cache-Control", "no-store")
    h.send_header(
        "Content-Security-Policy",
        "default-src 'none'; img-src 'self' data:; style-src 'self' 'unsafe-inline'; script-src 'self'; connect-src 'self'; base-uri 'none'; object-src 'none'; frame-ancestors 'none'; form-action 'none'",
    )
    h.send_header("Vary", "Accept-Encoding")
    if used:
        h.send_header("Content-Encoding", "gzip")
    h.send_header("Content-Length", str(len(body)))
    h.end_headers()
    h.wfile.write(body)


def _once(src, old, new):
    if src.count(old) != 1:
        raise ValueError("Unexpected spatial handler.")
    return src.replace(old, new)


def server_patch(src, once=_once):
    if "return svg305.reply(" in src:
        return src
    if "def quality252(" not in src or "def bytes252(" not in src:
        raise ValueError("Missing S252 response negotiation.")
    anchor = """     if u.query=='view=list':return catalog203(self,u,sp.query(d))
     return self.js(sp.query(d))"""
    return once(
        src,
        anchor,
        """     if (self.command=='GET' and d.get('view')=='svg' and d.keys()=={'view','id'}
         and len(u.query.split('&'))==2 and d['id'] in sp.META):
      import svg305
      return svg305.reply(self,sp,d,quality252,bytes252)
"""
        + anchor,
    )
