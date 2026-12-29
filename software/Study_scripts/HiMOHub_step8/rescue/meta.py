from cells import *


def fopen(path):
    f = open(path, "rb")
    z = f.read(2)
    f.close()
    if z == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def snippet(k, n=2):
    try:
        with fopen(loc(k)) as a:
            return "|".join(a.readline()[:50].strip() for j in range(n))
    except:
        return ""


if __name__ == "__main__":
    for p, y in sorted(profiles.items()):
        v = sorted(
            [k for k in y if files[k]["format"] == "mtx"], key=lambda k: -int(files[k]["bytes"])
        )
        if not v:
            continue
        k = v[0]
        a = files[k]
        print(
            p[:12],
            len(v),
            a["name"][:30],
            a["mtx_check"],
            a["n_obs"],
            a["n_vars"],
            repr(snippet(k, 6))[:170],
            flush=True,
        )
        for t in ["gene_file", "barcode_file"]:
            j = a[t]
            print(t, files.get(j, {}).get("name", j), repr(snippet(j))[:110])
