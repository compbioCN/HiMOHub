from agg import *
import subprocess as sub


def dense(tag, sep):
    f = cp(tag)
    with gzip.open(f, "rt") as raw:
        labels = next(raw).rstrip("\n\r").split(sep)
        if labels[0] in ["gene", "Gene"]:
            labels = labels[1:]
        assert len(set(labels)) == len(labels) and all(labels)
    base = str(cache / tag)
    o = Path(base + ".npz")
    if not o.exists():
        pig = sub.Popen(["pigz", "-dc", str(f)], stdout=sub.PIPE)
        ans = sub.run([str(cache.resolve() / "dense"), base, str(len(labels))], stdin=pig.stdout)
        pig.stdout.close()
        status = pig.wait()
        assert ans.returncode == status == 0, (tag, ans.returncode, status)
        data, ix, ptr = (np.fromfile(base + "." + ext, np.int32) for ext in ("val", "ix", "ptr"))
        z = sp.csc_matrix((data, ix, ptr), shape=(len(labels), len(ptr) - 1)).tocsr()
        sp.save_npz(o, z, compressed=False)
    else:
        z = sp.load_npz(o)
    genes = Path(base + ".gene").read_text().splitlines()
    assert len(genes) == z.shape[1]
    return z, labels, genes


if __name__ == "__main__":
    import concurrent.futures

    def process(row):
        t, sep = row
        z, x, gs = dense(t, sep)
        return t[:6], z.shape, z.nnz, len(set(gs)), sum(i.upper().startswith("MT-") for i in gs)

    tasks = [("7357eb", "\t")] + [
        (r["file_id"], s) for g, s in [("171213", "\t"), ("174609", ",")] for r in files(g)
    ]
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        for res in pool.map(process, tasks):
            print(res, flush=True)
