"""On-the-fly HTTP coding of complete public expression and comparison TSVs."""

import re, zlib
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlsplit, parse_qsl

MATRIX = "/api/matrix44/download"
BULK = "/api/bk31/download"
TABLES = {
    "matrix",
    "source",
    "genes",
    "annotation",
    "features",
    "gene_features",
    "probe_features",
    "scores",
    "loadings",
}


def scope(path):
    try:
        u = urlsplit(path)
        if u.path not in (MATRIX, BULK) or u.scheme or u.netloc or u.fragment:
            return False
        pairs = parse_qsl(u.query, strict_parsing=True, keep_blank_values=True, max_num_fields=8)
    except ValueError:
        return False
    d = dict(pairs)
    if (
        len(d) != len(pairs)
        or not re.fullmatch(r"[0-9]{1,6}", d.get("idx", ""))
        or not re.fullmatch(r"[A-Za-z0-9._-]{1,128}", d.get("key", ""))
    ):
        return False
    if u.path == BULK:
        return d.keys() == {"idx", "key", "view"} and d["view"] in TABLES
    return (
        d.keys() <= {"idx", "key", "view", "field", "a", "b", "level", "rows"}
        and d.get("view") == "compare"
        and not d.get("rows")
        and all(d.get(k) for k in ("field", "a", "b"))
        and d["field"] != "Custom columns"
        and d.get("level", "gene") in ("gene", "probe")
    )


def compress(chunks):
    # A single gzip member. Keep generator and socket on the handler thread.
    # Each of the existing three download slots can have at most one encoder.
    stream = iter(chunks)
    try:
        first = next(stream, None)
        if first is None:
            return
        codec = zlib.compressobj(1, zlib.DEFLATED, 31)
        yield codec.compress(first[:65536])

        # Overlap TSV formatting with zlib. Backpressure after three 64-KiB inputs.
        def pieces():
            for i in range(65536, len(first), 65536):
                yield bytes(first[i : i + 65536])
            for chunk in stream:
                for i in range(0, len(chunk), 65536):
                    yield bytes(chunk[i : i + 65536])

        pending = deque()
        with ThreadPoolExecutor(max_workers=1, thread_name_prefix="tsv370") as worker:
            for piece in pieces():
                pending.append(worker.submit(codec.compress, piece))
                while pending and (len(pending) >= 3 or pending[0].done()):
                    data = pending.popleft().result()
                    if data:
                        yield data
            while pending:
                data = pending.popleft().result()
                if data:
                    yield data
        yield codec.flush()
    finally:
        if hasattr(stream, "close"):
            stream.close()


def prepare(h, filename, mime, chunks, quality):
    if (
        h.command != "GET"
        or not filename.endswith(".tsv")
        or mime.split(";", 1)[0] != "text/tab-separated-values"
        or h.headers.get("Range") is not None
        or not scope(h.path)
    ):
        return None, chunks
    zipped, plain = quality(h.headers)
    if zipped:
        return "gzip", compress(chunks)
    if plain:
        return "identity", chunks
    if hasattr(chunks, "close"):
        chunks.close()
    return "reject", None


def server_patch(src, once):
    point = "  it=iter(chunks);first=next(it,None)"
    src = once(
        src,
        point,
        """  encoding370=None
  if self.path.startswith(('/api/matrix44/download?','/api/bk31/download?')):
   import transport370
   encoding370,chunks=transport370.prepare(self,filename,mime,chunks,quality252)
   if encoding370=='reject':
    self.send_response(406)
    self.send_header('Vary','Accept-Encoding')
    self.send_header('Cache-Control','no-store')
    self.send_header('Content-Length','0')
    self.end_headers()
    return
"""
        + point,
    )
    anchor = "  self.send_response(200);self.attach(filename,mime)"
    return once(
        src,
        anchor,
        anchor
        + """
  if encoding370:self.send_header('Vary','Accept-Encoding')
  if encoding370=='gzip':self.send_header('Content-Encoding','gzip')""",
    )


def build(out, *, assets=None):
    """No browser assets needed. The browser saves the original decoded TSV."""
    return {}
