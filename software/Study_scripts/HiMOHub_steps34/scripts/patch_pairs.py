from pair_check import *

win = {(x["key"], int(x["number"])): json.loads(x["groups"]) for x in rows("genetics/offsets.tsv")}
patches = Path("genetics/patches")
patches.mkdir(exist_ok=True)


def restore(x):
    k, i, r = x
    key = k + str(i)
    s = int(r["start"])
    l = int(r["limit"]) - s
    file = scratch / (key + ".tmp")
    q = sources[k]
    dest = root / (key + ".gz")
    if dest.exists():
        return
    try:
        buf = raw(k, r)
        tmp = bytearray(buf)
        log = []
        size = 262144 if "--wide" in sys.argv else 65536
        for a, b in win[k, i]:
            if a > l - 38000:
                continue
            lo = max(0, a - size)
            hi = min(l, a + size)
            d = part(q["url"], s + lo, s + hi - 1, int(q["expected_bytes"]), 4)
            tmp[lo:hi] = d
            changes = [j for j, (u, v) in enumerate(zip(buf[lo:hi], d)) if u != v]
            if not changes:
                continue
            m = min(changes) + lo
            n = max(changes) + lo + 1
            log.append(
                dict(
                    archive=k,
                    number=i,
                    offset=s + m,
                    nbytes=n - m,
                    changed=len(changes),
                    before=hashlib.sha256(buf[m:n]).hexdigest(),
                    after=hashlib.sha256(tmp[m:n]).hexdigest(),
                    file="patches/" + key + "_" + str(s + m) + ".bin",
                )
            )
        if not log:
            print("MISS", key, flush=True)
            return
        file.write_bytes(tmp)
        v = subprocess.run(
            [exe, str(file), "0", r["compressed"], r["expanded"], r["crc32"], r["name"]],
            capture_output=True,
        )
        file.unlink()
        if v.returncode:
            print("CRC_fail", key, log[0]["changed"], flush=True)
            return
        for t in log:
            a = t["offset"] - s
            (patches.parent / t["file"]).write_bytes(tmp[a : a + t["nbytes"]])
        write(patches / (key + ".tsv"), log)
        dest.write_bytes(gzip.compress(v.stdout, compresslevel=1, mtime=0))
        print("PASS", key, log[0]["changed"], flush=True)
    except Exception as e:
        print("ERR", key, repr(e), flush=True)


with cf.ThreadPoolExecutor(4) as pool:
    list(pool.map(restore, list(targets())))
print("left", len(list(targets())))
