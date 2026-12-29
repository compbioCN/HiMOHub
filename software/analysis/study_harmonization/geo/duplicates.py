from libraries import *


def raw():
    d = {}
    for g in ["151177", "183047"]:
        for r in results(g):
            z = sp.load_npz(cache / (r["file_id"] + ".npz"))
            h = hashlib.sha256()
            for v in (z.indptr, z.indices, z.data):
                h.update(v.tobytes())
            d.setdefault(h.hexdigest(), []).append((g, r["name"].split("_")[0]))
    out = []
    for k, x in d.items():
        if len(x) > 1:
            assert len(x) == 2 and x[0][0] != x[1][0]
            out.append(
                dict(
                    source_a=gse(x[0][0]),
                    sample_a=x[0][1],
                    source_b=gse(x[1][0]),
                    sample_b=x[1][1],
                    sha256_csr_i32=k,
                )
            )
    tab(here / "exact_duplicates.tsv", out)
    print(len(out), "identical input matrices")


if __name__ == "__main__":
    raw()
