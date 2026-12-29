"""Serve portable HiMOHub catalogue links and corrected ST001949 metadata, preserving archives."""

from pathlib import Path
from io import BytesIO
from hashlib import sha256
from zipfile import ZipFile
from threading import Lock
import re, json, os

if __package__:
    from . import citation426
else:
    import citation426

D = Path(__file__).resolve().parent
BASE = D.parents[1] / "HiMOHub_step99/array237/workbook237"
PUBLIC = D / "public"
CANONICAL = b"https://himohub.sklod.top"
LOCAL = re.compile(rb"https?://(?:127\.0\.0\.1|localhost|\[::1\])(?::[0-9]+)?(?=/)", re.I)
NAMES = ("HiMOHub31.xlsx", "coverage.tsv", "matrices.tsv")


def convert(name, raw):
    if name not in NAMES:
        return raw
    if name.endswith(".tsv"):
        raw = LOCAL.sub(CANONICAL, raw)
        return citation426.coverage(raw) if name == "coverage.tsv" else raw
    buf = BytesIO()
    with ZipFile(BytesIO(raw)) as src, ZipFile(buf, "w") as dst:
        updates = citation426.adjust(src)
        dst.comment = src.comment
        for item in src.infolist():
            data = updates[item.filename] if item.filename in updates else src.read(item)
            if item.filename.endswith((".xml", ".rels")):
                data = LOCAL.sub(CANONICAL, data)
            dst.writestr(item, data)
    return buf.getvalue()


def digest(raw):
    return sha256(raw).hexdigest()


def build():
    PUBLIC.mkdir(exist_ok=True)
    index = {}
    for name in NAMES:
        raw = (BASE / name).read_bytes()
        output = convert(name, raw)
        index[name] = {
            "source": digest(raw),
            "public": digest(output),
            "origin": CANONICAL.decode(),
        }
        path = PUBLIC / name
        path.with_suffix(".tmp").write_bytes(output)
        path.with_suffix(".tmp").replace(path)
    tmp_index = PUBLIC / "index.tmp"
    tmp_index.write_text(json.dumps(index, indent=2) + "\n")
    tmp_index.replace(PUBLIC / "index.json")


class Catalog:
    """Warm on startup. A regenerated source invalidates its own cached copy only."""

    def __init__(self, base):
        self.base = base
        self.lock = Lock()
        self.entries = {}
        index = PUBLIC / "index.json"
        self.index = json.loads(index.read_text()) if index.exists() else {}
        for name in NAMES:
            self.read(name)

    def read(self, name):
        if name not in NAMES:
            raise ValueError("Unexpected catalogue file")
        path = self.base / name
        with self.lock:
            s = path.stat()
            stamp = (s.st_ino, s.st_mtime_ns, s.st_size, s.st_ctime_ns)
            if self.entries.get(name, (None,))[0] == stamp:
                return self.entries[name][1]
            raw = path.read_bytes()
            cached = PUBLIC / name
            record = self.index.get(name, {})
            data = None
            if (
                record.get("origin") == CANONICAL.decode()
                and record.get("source") == digest(raw)
                and cached.is_file()
            ):
                candidate = cached.read_bytes()
                if record.get("public") == digest(candidate):
                    data = candidate
            if data is None:
                data = convert(name, raw)
            self.entries[name] = stamp, data
            return data


if __name__ == "__main__":
    build()
