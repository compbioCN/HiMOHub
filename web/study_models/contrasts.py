"""Materialize the exact matrix catalog matrix tests, keeping both directions and all tested rows."""

import os, json, gzip, sys, itertools, hashlib, csv, traceback
from pathlib import Path
import numpy as np

W = Path(__file__).resolve().parent
D = W.parent / "matrix_catalog"
if __name__ == "__main__":
    for folder in (
        D / "analysis",
        D / "matrix",
        W.parent / "cellular_landscape",
        W.parent / "HiMOAgent/cost256",
    ):
        sys.path.insert(0, str(folder))
import service_matrix44 as svc, compare44
import design46

design46.apply(svc.INDEX)


def key_for(k, field, a, b):
    v = [k, field, a, b]
    if k in design46.revised:
        v.extend(["revision2", svc.INDEX[k]["donors"], svc.INDEX[k]["fields"][field]])
    return hashlib.sha256(json.dumps(v, separators=(",", ":")).encode()).hexdigest()[:24]


def folder(k, field, a, b):
    return W / "cache" / key_for(k, field, a, b)


def write(path, text):
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(text, ensure_ascii=False, allow_nan=False))
    tmp.replace(path)


def process(k):
    r = svc.INDEX[k]
    res = []
    try:
        mat = None
        for f, groups in r["fields"].items():
            for a, b in itertools.combinations(groups, 2):
                try:
                    one, two, summary = svc.design(r, dict(field=f, a=a, b=b))
                except ValueError:
                    continue
                loc = folder(k, f, a, b)
                loc.mkdir(exist_ok=True)
                dest = loc / "info.json"
                if dest.exists():
                    res.append(json.loads(dest.read_text()))
                    continue
                if mat is None:
                    mat = svc.open_matrix(k, r)
                x, feat, gene, scale = mat
                rec = dict(
                    idx=r["idx"],
                    key=k,
                    field=f,
                    a=a,
                    b=b,
                    n1=summary["n1"],
                    n2=summary["n2"],
                    paired=summary["paired"],
                    missing=summary["missingDonor"],
                    scale=scale,
                    tested=0,
                    hits=0,
                    mapped=0,
                    ora_libs=0,
                    ora_tests=0,
                )
                try:
                    out, order = svc.differential(x, one, two, summary["paired"], None)
                except ValueError as err:
                    if not str(err).startswith("No testable features"):
                        raise
                    write(dest, rec)
                    res.append(rec)
                    continue
                rec.update(tested=len(out), hits=int((out[:, 8] < 0.05).sum()))
                np.save(loc / "results.npy", out, allow_pickle=False)
                np.save(loc / "order.npy", order.astype("int32"), allow_pickle=False)
                if gene:
                    mapped = [gene(int(j)) for j in out[:, 0]]
                    counts = svc.Counter(mapped)
                    rows = [
                        (symbol, float(v[3] - v[4]), float(v[7]), float(v[8]))
                        for symbol, v in zip(mapped, out)
                        if symbol and counts[symbol] == 1
                    ]
                    rec["mapped"] = len(rows)
                    if len(rows) >= 5:
                        for lib in compare44.SETS:
                            ora = compare44.ora(rows, library=lib)
                            rec["ora_libs"] += int(ora["tested"] > 0)
                            rec["ora_tests"] += ora["tested"] * (
                                int(ora["up_n"] > 0) + int(ora["down_n"] > 0)
                            )
                            with gzip.open(loc / (lib + ".json.gz"), "wt", compresslevel=1) as fp:
                                fp.write(json.dumps(ora, allow_nan=False, separators=(",", ":")))
                write(dest, rec)
                res.append(rec)
    except Exception as exc:
        print("Error", k, traceback.format_exc(), flush=True)
    return res


def run():
    import multiprocessing as mp, time

    start = time.monotonic()
    work = [
        r
        for r in csv.DictReader((D / "release/matrices.tsv").open(), delimiter="\t")
        if int(r["eligible_pairs"])
    ]
    work.sort(key=lambda r: -int(r["eligible_pairs"]) * int(r["m"]))
    assert len(work) == 1262
    data = []
    with mp.get_context("fork").Pool(12) as pool:
        for n, result in enumerate(pool.imap_unordered(process, [r["key"] for r in work]), 1):
            data.extend(result)
            if n % 50 == 0:
                print(
                    "matrices",
                    n,
                    "comparisons",
                    len(data),
                    "elapsed",
                    round(time.monotonic() - start),
                    flush=True,
                )
    assert len(data) == 4415, len(data)
    data.sort(key=lambda x: (x["idx"], x["key"], x["field"], x["a"], x["b"]))
    labels = {r["key"]: r for r in work}
    for d in data:
        d.update({v: labels[d["key"]][v] for v in ["project", "assay"]})
        x, y, m = svc.design(svc.INDEX[d["key"]], d)
        d["design"] = design46.canonical(d["key"], x, y, d["paired"])
        d["unmatched"] = m["unmatched"]
        d["link"] = labels[d["key"]]["open"].replace("http://127.0.0.1:8765", "")
        d["id"] = key_for(d["key"], d["field"], d["a"], d["b"])
    write(W / "release/contrasts.json", data)
    with (W / "release/contrasts.tsv").open("w") as o:
        w = csv.DictWriter(o, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    print(
        "rows",
        sum(r["tested"] for r in data),
        "testable",
        sum(bool(r["tested"]) for r in data),
        "with ORA",
        sum(bool(r["ora_libs"]) for r in data),
        flush=True,
    )


if __name__ == "__main__":
    run()
