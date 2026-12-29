from remote import *
import zlib, gzip

out = scratch / "qtl"
out.mkdir(exist_ok=True)
sources = {
    r["name"].split("_")[0]: r for r in rows(T / "manifest.tsv") if r["name"].endswith("_eQTLs.zip")
}


def small():
    sel = []
    for key, r in sources.items():
        for n, x in enumerate(rows("genetics/" + key + "_members.tsv")):
            if "cis_qtl_pairs" in x["name"]:
                continue
            m = x["name"].split("/")
            t = "top" if key == "interaction" else "qval" if "qval" in m[-1] else "independent"
            sel.append(dict(archive=key, number=n, context=m[0], term=m[3], kind=t, **x))
    return sel


def take(x):
    key = x["archive"]
    r = sources[key]
    a = int(x["start"])
    b = int(x["limit"]) - 1
    final = out / (key + str(x["number"]) + ".gz")
    if final.exists():
        return
    try:
        if x["complete_range"] == "1":
            with Path(r["path"]).with_name(".partial").open("rb") as f:
                f.seek(a)
                d = f.read(b - a + 1)
        else:
            d = part(r["url"], a, b, int(r["expected_bytes"]), 3)
        assert d[:4] == b"PK\x03\x04"
        l, e = struct.unpack_from("<HH", d, 26)
        j = 30 + l + e
        assert d[30 : 30 + l].decode() == x["name"]
        v = zlib.decompress(d[j : j + int(x["compressed"])], -15)
        assert (len(v), zlib.crc32(v)) == (int(x["expanded"]), int(x["crc32"]))
        if x["kind"] == "top":
            v = gzip.decompress(v)
        p = final.with_suffix(".temp")
        with gzip.open(p, "wb", compresslevel=2) as fo:
            fo.write(v)
        p.rename(final)
    except Exception as ex:
        print("ERR", key, x["number"], repr(ex), flush=True)


if __name__ == "__main__":
    sel = small()
    write("genetics/summaries.tsv", sel)
    work = sorted(
        sel,
        key=lambda a: (
            a["complete_range"] != "1",
            a["kind"] == "independent",
            int(a["compressed"]),
        ),
    )
    with cf.ThreadPoolExecutor(6) as pool:
        for i, _ in enumerate(pool.map(take, work)):
            if i % 30 == 0:
                print(i, len(list(out.glob("*.gz"))), flush=True)
    print("finished", len(list(out.glob("*.gz"))), len(sel))
