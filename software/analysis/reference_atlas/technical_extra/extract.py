from stage import *
import subprocess as sub, zipfile
import numpy as np
import scipy.sparse as sp


def tag(pre):
    return next(f for f in selected if f.startswith(pre))


def data(idx):
    return [
        f
        for f in selected
        if ms[idx] in fs[f]["project"].split("|")
        and fs[f]["format"] == "text_or_table"
        and "AllSample" not in fs[f]["name"]
    ]


def dense(f):
    p = C / f
    sep = " " if f.startswith("ccd43b") else "," if fs[f]["name"].endswith(".csv.gz") else "\t"
    with gzip.open(p, "rt") as h:
        labels = next(h).rstrip("\r\n").split(sep)
        if labels[0] == "gene":
            labels = labels[1:]
        labels = [x.strip('"') for x in labels]
        assert len(set(labels)) == len(labels)
    base = C / (f[:9])
    file = base.with_suffix(".npz")
    if not file.exists():
        pr = sub.Popen(["pigz", "-p", "1", "-dc", str(p)], stdout=sub.PIPE)
        task = sub.run([str(C / "dense"), str(base), str(len(labels))], stdin=pr.stdout)
        pr.stdout.close()
        assert pr.wait() == task.returncode == 0, (f, task.returncode)
        a, b, c = [np.fromfile(str(base) + "." + v, "<i4") for v in ("val", "ix", "ptr")]
        x = sp.csc_matrix((a, b, c), shape=(len(labels), len(c) - 1)).tocsr()
        sp.save_npz(file, x, compressed=False)
    else:
        x = sp.load_npz(file)
    genes = [s.strip('"') for s in base.with_suffix(".gene").read_text().splitlines()]
    assert x.shape == (len(labels), len(genes))
    return x, genes, labels


def run(f):
    try:
        x, g, l = dense(f)
        print("dense", fs[f]["name"], x.shape, x.nnz, flush=True)
    except Exception as e:
        print("error", f, str(e), flush=True)


def rr(k):
    f = tag({"skin": "8520a6", "nmo": "97a41f", "ra": "5af10c"}[k])
    p = C / f
    if not p.exists():
        return print("waiting", k)
    if k == "skin":
        a = gzip.open(p, "rb")
    if k == "nmo":
        a = zipfile.ZipFile(p).open("nmo25_pbmc.rds")
    if k == "ra":
        a = p.open("rb")
    with a, open(C / (k + ".rds"), "wb") as h:
        shutil.copyfileobj(a, h, 2**22)
    print("r", k, time.asctime())
    sub.run(["Rscript", "--vanilla", "object.R", k], check=True)
    print("done", k, time.asctime())


if __name__ == "__main__":
    sub.run(["g++", "-std=c++17", "-O3", "dense.cpp", "-o", str(C / "dense")], check=True)
    with ThreadPoolExecutor(6) as pool:
        t = [pool.submit(rr, k) for k in ("ra", "skin", "nmo")]
        list(pool.map(run, [f for i in (18, 22, 19, 20) for f in data(i)]))
        for q in t:
            q.result()
