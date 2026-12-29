from pairs import *
import re


def targets():
    for k in sources:
        for i, r in enumerate(rows("genetics/" + k + "_members.tsv")):
            if (
                r["complete_range"] == "1"
                and "cis_qtl_pairs" in r["name"]
                and not (root / (k + str(i) + ".gz")).exists()
            ):
                yield k, i, r


def raw(k, r):
    p = Path(sources[k]["path"])
    if not p.exists():
        p = p.with_name(".partial")
    with p.open("rb") as f:
        f.seek(int(r["start"]))
        return f.read(int(r["limit"]) - int(r["start"]))


def fail(kir):
    k, i, r = kir
    buf = raw(k, r)
    s = int(r["start"])
    z = zlib.decompressobj(-15)
    j = 30 + sum(struct.unpack_from("<HH", buf, 26))
    crc = 0
    n = 0
    mode = "crc"
    t = -1
    holes = [(s + x.start(), x.end() - x.start()) for x in re.finditer(b"\0{50,}", buf)]
    try:
        for a in range(j, len(buf), 65536):
            d = z.decompress(buf[a : a + 65536])
            n += len(d)
            crc = zlib.crc32(d, crc)
    except Exception as e:
        mode = str(e)
        t = s + a
    rec = dict(
        key=k,
        number=i,
        mode=mode,
        offset=t,
        holes=str(holes),
        start=s,
        length=len(buf),
        expanded=n,
        crc=crc,
        expected=r["crc32"],
    )
    print(k, i, mode, t, holes, flush=True)
    return rec


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(5) as pool:
        write("genetics/corruption.tsv", pool.map(fail, list(targets())))
