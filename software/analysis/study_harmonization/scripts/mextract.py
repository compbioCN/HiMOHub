from mstage import *
import gzip, re

probes = {x["probe"].encode() for x in rows("methyl/cpg_map.tsv")}


def extract(r):
    a = root / r["name"]
    p = Path("methyl/input") / r["name"]
    n = 0
    done = False
    with gzip.open(a, "rb") as f, gzip.open(p, "wb", compresslevel=4) as g:
        for l in f:
            if l.startswith(b"!series_matrix_table_begin"):
                break
        cols = next(f).replace(b'"', b"")
        g.write(cols)
        for l in f:
            if l.startswith(b"!series_matrix_table_end"):
                done = True
                break
            if l[1:11] in probes or l[:10] in probes:
                g.write(l.replace(b'"', b""))
                n += 1
        assert done
        f.read()
    print(r["name"], n, flush=True)
    return dict(
        file_id=r["file_id"],
        project=r["projects"],
        name=r["name"],
        probes=n,
        sha256=hashlib.file_digest(a.open("rb"), "sha256").hexdigest(),
    )


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(7) as pool:
        write("methyl/extract.tsv", pool.map(extract, files))
