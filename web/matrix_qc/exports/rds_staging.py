"""Copy complete verified gzip members containing the assays, staging metadata separately.
The backend Seurat writer emits native serialization v3 with 4 MiB gzip members.
No member containing a local label is included in the reusable expression prefix.
"""

import os, mmap, sys, json, zipfile, struct, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from prepare import HERE, BASE

OLD = BASE / "seurat30"
DEST = HERE / "seurat30"
GZ = b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x04\xff"


def plans():
    out = []
    for i in range(260):
        c = json.loads((OLD / "checks" / f"{i}.json").read_bytes())
        assert c["id"] == i and c["verified"] and sum(a["n"] for a in c["parts"]) == c["profiles"]
        multi = len(c["parts"]) > 1
        src = OLD / "results" / (str(i) + (".zip" if multi else ".rds"))
        assert src.stat().st_size == c["bytes"] and src.stat().st_mtime_ns == c["mtime_ns"]
        offset = 0
        for p in c["parts"]:
            assert p["id"] == i
            a = 0
            if multi:
                with zipfile.ZipFile(src) as z:
                    f = z.getinfo(p["file"])
                    assert f.compress_type == zipfile.ZIP_STORED and f.file_size == p["bytes"]
                    z.fp.seek(f.header_offset + 26)
                    name, extra = struct.unpack("<HH", z.fp.read(4))
                    a = f.header_offset + 30 + name + extra
            else:
                assert p["file"] == src.name
            out.append(dict(p, src=str(src), start=a, offset=offset))
            offset += p["n"]
    assert len(out) == 318
    return out


def folder(p):
    return DEST / "work" / ("%s_%s" % (p["id"], p["part"]))


def copy_prefix(src, dst, pos, stop):
    # backend can reside on NFS while staging remains on the local volume.
    # Read only whole reusable gzip members and never copy the metadata tail.
    same_device = os.fstat(src.fileno()).st_dev == os.fstat(dst.fileno()).st_dev
    while pos < stop:
        if same_device:
            n = os.copy_file_range(
                src.fileno(), dst.fileno(), min(stop - pos, 1 << 26), offset_src=pos
            )
        else:
            block = os.pread(src.fileno(), min(stop - pos, 1 << 22), pos)
            n = dst.write(block)
            if n != len(block):
                raise OSError("Short Seurat staging write")
        if not n:
            raise EOFError("Truncated Seurat archive")
        pos += n


def stage(p):
    d = folder(p)
    d.mkdir(exist_ok=True)
    partial = d / "part.partial"
    if partial.exists():
        assert partial.stat().st_nlink == 1
        if (d / "staged.json").is_file():
            return p["bytes"]
    nblocks = p["nnz"] * 12 // 4194304
    a = p["start"]
    end = a + p["bytes"]
    with open(p["src"], "rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
        assert data[a : a + 10] == GZ
        start = a
        for j in range(nblocks):
            start = data.find(GZ, start + 10, end)
            assert start > 0 and data[start - 4 : start] == b"\x00\x00\x40\x00"
        with (d / "part.partial").open("wb") as dst:
            copy_prefix(f, dst, a, start)
        assert (d / "part.partial").stat().st_size == start - a
        # Retain no extra local copy of the metadata. Tail is read from the original file.
        (d / "staged.json").write_text(json.dumps(dict(p, tail=start)))
    return p["bytes"]


if __name__ == "__main__":
    t = time.monotonic()
    tasks = sorted(plans(), key=lambda p: p["bytes"])
    total = 0
    with ThreadPoolExecutor(4) as pool:
        for j, n in enumerate(pool.map(stage, tasks), 1):
            total += n
            if not j % 15 or j == len(tasks):
                print(j, total, round(time.monotonic() - t, 2), flush=True)
