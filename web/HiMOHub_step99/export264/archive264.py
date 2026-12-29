"""Chunked input and output for the exact columns in the public S258 saved tables."""

from contextlib import ExitStack
import json, math, re
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
from numpy.lib.format import read_magic, read_array_header_1_0
from assay255.book255 import Stream

BLOCK = 4096
PART_SIZE = 1000000
BOM = b"\xef\xbb\xbf"
controls = re.compile(r"[\x00-\x1f\x7f\\]")


def literal(s):
    if not s:
        return ""
    # Reversible across dangerous formula prefixes and genuine leading apostrophes.
    if s.startswith("'") or s.lstrip(" \t\r\n\ufeff\u00a0")[:1] in (
        "=",
        "+",
        "-",
        "@",
        "＝",
        "＋",
        "－",
        "＠",
    ):
        s = "'" + s
    if controls.search(s):
        s = controls.sub(
            lambda m: {"\t": "\\t", "\n": "\\n", "\r": "\\r", "\\": "\\\\"}.get(
                m[0], "\\x%02x" % ord(m[0])
            ),
            s,
        )
    if '"' in s:
        s = '"' + s.replace('"', '""') + '"'
    return s


def field(v):
    if type(v) is float:
        return str(v) if math.isfinite(v) else ""
    if type(v) is int:
        return str(v)
    if isinstance(v, bytes):
        return literal(v.decode("utf-8", errors="replace"))
    if v is None:
        return ""
    if isinstance(v, (list, dict)):
        v = json.dumps(v, ensure_ascii=False)
    return literal(str(v))


def array_headers(stack, file, columns, n):
    book = stack.enter_context(ZipFile(file))
    if book.namelist() != [s + ".npy" for s in columns]:
        raise ValueError("Saved columns changed.")
    readers = {}
    for col in columns:
        f = stack.enter_context(book.open(col + ".npy"))
        if read_magic(f) != (1, 0):
            raise ValueError("Unexpected table version.")
        shape, _, dtype = read_array_header_1_0(f)
        kind = "S" if col in ("feature", "gene") else "i" if col == "samples" else "f"
        if shape != (n,) or dtype.kind != kind or dtype.itemsize > 128:
            raise ValueError("Unexpected saved column.")
        readers[col] = (f, dtype)
    return readers


def read(f, dtype, length):
    size = length * dtype.itemsize
    raw = f.read(size)
    if len(raw) != size:
        raise ValueError("Incomplete saved result table.")
    return np.frombuffer(raw, dtype=dtype, count=length)


def stream(meta, columns, file):
    """No temporary files. Closing the iterator releases all ZIP members immediately."""
    n = meta["total_result_rows"]
    q = meta["query"].lower().encode("utf-8")
    summary = dict(meta)
    parts = []
    rows = 0
    buf = Stream()
    with ExitStack() as stack:
        readers = array_headers(stack, file, columns, n)
        out = stack.enter_context(ZipFile(buf, "w", compression=ZIP_DEFLATED, compresslevel=2))
        header = BOM + ("\t".join([*columns, "result_row"]) + "\n").encode()
        with ExitStack() as active:

            def start_file():
                active.close()
                filename = "results-%03d.tsv" % (len(parts) + 1)
                parts.append({"file": filename, "rows": 0})
                member = active.enter_context(out.open(filename, "w"))
                member.write(header)
                return member

            target = start_file()
            yield buf.take()
            for start in range(0, n, BLOCK):
                length = min(BLOCK, n - start)
                values = [read(*readers[col], length).tolist() for col in columns]
                if q:
                    names = [values[columns.index(col)] for col in meta["search_fields"]]
                    positions = (
                        i for i, x in enumerate(zip(*names)) if any(q in term.lower() for term in x)
                    )
                else:
                    positions = range(length)
                packet = bytearray()
                for j in positions:
                    if parts[-1]["rows"] == PART_SIZE:
                        if packet:
                            target.write(packet)
                            packet.clear()
                        target = start_file()
                    row = "\t".join(field(col[j]) for col in values)
                    packet.extend((row + "\t" + str(start + j + 1) + "\n").encode("utf-8"))
                    parts[-1]["rows"] += 1
                    rows += 1
                if packet:
                    target.write(packet)
                if buf.buf:
                    yield buf.take()
            for f, dtype in readers.values():
                if f.read(1):
                    raise ValueError("Unexpected data after saved rows.")
        summary["matched_rows"] = rows
        summary["result_parts"] = parts
        summary["columns"] = [*columns, "result_row"]
        out.writestr(
            "manifest.json",
            json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8"),
        )
        out.writestr(
            "manifest.tsv",
            BOM
            + b"field\tvalue\n"
            + "".join(k + "\t" + field(v) + "\n" for k, v in summary.items()).encode("utf-8"),
        )
    yield buf.take()
