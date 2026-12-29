"""Update only the two verified R STRSXP vectors for local metadata + active.ident levels.
All assays, factor codes, cell names, embeddings and feature metadata are preserved.
Checks use the exact backend verified source and require bytewise round-trip reversibility.
"""

from common import *
from rds_staging import plans, folder, DEST, OLD, stage
import struct, gzip, zipfile, re, zlib
from collections import defaultdict


def vector(values, codes):
    entries = []
    for label in values:
        data = label.encode("utf-8")
        entries.append(struct.pack("<II", 9, len(data)) + data)
    return struct.pack("<II", 16, len(codes)) + b"".join(entries[v] for v in codes)


def convert(p, g, new):
    i = p["id"]
    d = folder(p)
    s = json.loads((d / "staged.json").read_bytes())
    assert all(s[k] == v for k, v in p.items())
    old = previous(i)
    start = s["tail"] - s["start"]
    with open(p["src"], "rb") as src:
        src.seek(s["tail"])
        b = gzip.decompress(src.read(s["bytes"] - start))
    codes = g[p["offset"] : p["offset"] + p["n"]].tolist()
    levels = list(dict.fromkeys(codes))
    assert len(codes) == p["n"]
    assert sum(1 for _ in re.finditer(rb"L[0-9]+ \xc2\xb7 ", b)) == len(codes) + len(levels), (
        i,
        "label_count",
    )
    a1 = vector(old, codes)
    a2 = vector(old, levels)
    b1 = vector(new, codes)
    b2 = vector(new, levels)
    x = b.find(a1)
    y = b.find(a2, x + len(a1))
    assert x >= 0 and y >= x + len(a1), (i, p["part"], x, y, "STRSXP vector mismatch")
    bx = b[:x] + b1 + b[x + len(a1) : y] + b2 + b[y + len(a2) :]
    checkonly = os.environ.get("TEST_ONLY") == "1"
    if checkonly and not os.environ.get("R_TEST_FILE"):
        return
    assert not (HERE / "release.json").exists()
    partial = d / "part.partial"
    assert partial.stat().st_nlink == 1 and partial.stat().st_size >= start
    with partial.open("rb+") as dest:
        dest.seek(start)
        dest.truncate()
        dest.write(gzip.compress(bx, compresslevel=1, mtime=0))
        dest.seek(start)
        got = gzip.decompress(dest.read())
    yy = y + len(b1) - len(a1)
    assert got == bx and got[x : x + len(b1)] == b1 and got[yy : yy + len(b2)] == b2
    assert got[:x] + a1 + got[x + len(b1) : yy] + a2 + got[yy + len(b2) :] == b
    return partial


def publish(tasks):
    i = tasks[0]["id"]
    check = DEST / "checks" / f"{i}.json"
    if check.is_file() and json.loads(check.read_bytes())["digest"] == digest(i):
        return
    g = load(i)
    new = labels(i)
    src = Path(tasks[0]["src"])
    out = DEST / "results" / src.name
    record = json.loads((OLD / "checks" / f"{i}.json").read_bytes())
    assert len(g) == record["profiles"]
    parts = []
    for p, part in zip(tasks, record["parts"]):
        if not (folder(p) / "staged.json").is_file():
            raise FileNotFoundError(str(folder(p)))
        patch = convert(p, g, new)
        if os.environ.get("TEST_ONLY") == "1":
            continue
        stat = patch.stat()
        part.update(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
        parts.append(patch)
    if os.environ.get("TEST_ONLY") == "1":
        return
    assert len(parts) == len(record["parts"])
    if len(parts) == 1:
        # Hard link avoids an additional copy. Never mutate a released inode.
        stagefile = out.with_suffix(".tmp")
        if stagefile.exists():
            stagefile.unlink()
        os.link(parts[0], stagefile)
        stagefile.replace(out)
    else:
        tmp = out.with_suffix(".tmp")
        with (
            zipfile.ZipFile(src) as z,
            zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED, allowZip64=True) as target,
        ):
            assert set(z.namelist()) == {"README.txt", "parts.tsv"} | {p["file"] for p in tasks}
            for fname in ("README.txt", "parts.tsv"):
                target.writestr(fname, z.read(fname))
            for p, part in zip(tasks, parts):
                target.write(part, p["file"])
        with zipfile.ZipFile(tmp) as checkzip:
            assert checkzip.testzip() is None
        tmp.replace(out)
    record.update(
        bytes=out.stat().st_size,
        mtime_ns=out.stat().st_mtime_ns,
        digest=digest(i),
        local_labels_version=60,
    )
    atomic(check, record)


def jobs():
    tasks = defaultdict(list)
    for p in plans():
        tasks[p["id"]].append(p)
    return tasks


if __name__ == "__main__":
    tasks = jobs()
    ids = list(map(int, sys.argv[1:])) or sorted(
        tasks, key=lambda i: -sum(p["bytes"] for p in tasks[i])
    )
    if os.environ.get("STAGED_ONLY") == "1":
        ids = [i for i in ids if all((folder(p) / "staged.json").is_file() for p in tasks[i])]
    run(publish, [tasks[i] for i in ids], 10)
