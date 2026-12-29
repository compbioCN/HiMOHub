"""Incrementally verify eQTL ZIP members and salvage embedded XML errors. Reads all originals without modification.
Usage python3 scripts/check_zip.py /path/to/new-cache  [--offline] [--first 5]
"""

from base import *
import argparse, zlib, struct, tempfile, datetime


def verify(r, v):
    assert v[0:4] == b"PK\x03\x04"
    x, y = struct.unpack_from("<HH", v, 26)
    assert v[30 : 30 + x].decode() == r["name"]
    start = 30 + x + y
    end = start + int(r["compressed"])
    z = zlib.decompressobj(-15)
    n = crc = 0
    for j in range(start, end, 131072):
        data = z.decompress(v[j : min(j + 131072, end)])
        n += len(data)
        crc = zlib.crc32(data, crc)
    assert not z.unused_data and z.eof and n == int(r["expanded"]) and crc == int(r["crc32"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--first", type=int)
    args = parser.parse_args()
    d = args.dest.resolve()
    assert ROOT not in d.parents and d != ROOT
    d.mkdir(exist_ok=True, mode=0o700, parents=True)
    assert d.stat().st_uid == os.getuid() and not (d.stat().st_mode & 0o022)
    os.environ["SC_CACHE"] = str(d)
    from remote import part

    sources = {
        r["name"].split("_")[0]: r
        for r in rows(T / "manifest.tsv")
        if r["name"].endswith("_eQTLs.zip")
    }
    pre = {(r["archive"], r["number"]): r for r in rows("genetics/patchlist.tsv")}
    counts = collections.Counter()
    for k, src in sources.items():
        p = Path(src["path"])
        if not p.is_file():
            p = p.with_name(".partial")
        stat = p.stat()
        with p.open("rb") as f:
            for i, r in enumerate(rows("genetics/" + k + "_members.tsv")):
                lo = int(r["start"])
                hi = int(r["limit"])
                stamp = d / (k + str(i) + ".json")
                if hi > stat.st_size:
                    break
                if args.first and i >= args.first:
                    break
                f.seek(lo)
                v = bytearray(f.read(hi - lo))
                digest = hashlib.sha256(v).hexdigest()
                if stamp.exists() and json.loads(stamp.read_text()).get("sha256") == digest:
                    counts["cached"] += 1
                    continue
                changes = []
                try:
                    try:
                        verify(r, v)
                    except (AssertionError, zlib.error):
                        if (k, str(i)) in pre:
                            u = pre[k, str(i)]
                            start = int(u["offset"]) - lo
                            b = Path("genetics", u["file"]).read_bytes()
                            assert (
                                hashlib.sha256(b).hexdigest() == u["after"]
                                and hashlib.sha256(v[start : start + len(b)]).hexdigest()
                                == u["before"]
                            )
                            v[start : start + len(b)] = b
                            changes.append([start, b.hex()])
                        while (j := v.find(b"<Error><Code>")) != -1 and not args.offline:
                            y = v.find(b"</Error>", j, j + 4096)
                            assert y > j
                            a = j
                            b = y + 8
                            received = part(
                                src["url"], lo + a, lo + b - 1, int(src["expected_bytes"])
                            )
                            assert b"<Error><Code>" not in received
                            v[a:b] = received
                            changes.append([a, received.hex()])
                        verify(r, v)
                    mode = "repaired" if changes else "original"
                    counts[mode] += 1
                    tmp = stamp.with_suffix(".tmp")
                    tmp.write_text(
                        json.dumps(
                            dict(
                                name=r["name"],
                                sha256=digest,
                                crc32=r["crc32"],
                                length=len(v),
                                offset=lo,
                                relative_hex_patches=changes,
                                view_sha256=hashlib.sha256(v).hexdigest(),
                            )
                        )
                    )
                    tmp.replace(stamp)
                except Exception as e:
                    counts["unresolved"] += 1
                    print(k, i, "failed", type(e).__name__, flush=True)
                if i % 100 == 0:
                    print(k, i, counts, flush=True)
    print(counts)
    if counts["unresolved"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
