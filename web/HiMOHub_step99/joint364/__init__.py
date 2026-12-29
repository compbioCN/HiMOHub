from pathlib import Path
from functools import lru_cache
import json, gzip, hashlib
from workflows356 import replace

D = Path(__file__).resolve().parent


@lru_cache(maxsize=1)
def tables():
    summary = json.loads((D / "summary.json").read_text())
    packet = (D / "GSE266616_ileum_both.tsv.gz").read_bytes()
    if hashlib.sha256(packet).hexdigest() != summary["sha256"]:
        raise ValueError
    raw = gzip.decompress(packet)
    if hashlib.sha256(raw).hexdigest() != summary["text"]:
        raise ValueError
    return raw, packet


def endpoint(h, u, quality):
    if u.query or u.fragment:
        return h.send(400, "Use the fixed terminal ileum comparison.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    try:
        body = tables()[int(bool(zipped))]
    except (ValueError, OSError):
        return h.send(503, "Table unavailable.")
    h.send_response(200)
    h.attach("GSE266616_ileum_both.tsv", "text/tab-separated-values; charset=utf-8")
    h.send_header("Vary", "Accept-Encoding")
    h.send_header("Content-Length", str(len(body)))
    if zipped:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True


def server_patch(src, once):
    at = "   if p=='/api/ileum362.json' or p.startswith('/api/ileum362/'):"
    return once(
        src,
        at,
        "   if p=='/api/ileum364.tsv':\n    import joint364\n    return joint364.endpoint(self,u,quality252)\n"
        + at,
    )


def build(out):
    s = (D.parents[1] / "HiMOHub_step362/public/study44.js").read_text()
    at = "function regional362(block,term){"
    s = replace(s, at, (D / "index.js").read_text() + "\n" + at)
    at = " wrap.append(style)"
    s = replace(
        s,
        at,
        at
        + "\n style.textContent+="
        + json.dumps((D / "style.css").read_text())
        + "\n joint364(wrap,pick)",
    )
    (out / "study44.js").write_text(s)
