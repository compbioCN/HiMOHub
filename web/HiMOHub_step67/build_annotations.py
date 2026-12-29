"""Tabulate project types by recombining the verified Step 8 cells, including denominators."""

import groups67 as g, numpy as np, json, csv, gzip, sys, collections, multiprocessing

D = g.BASE
R = D.parent
sys.path[:0] = [str(R / "HiMOHub_step46"), str(R / "HiMOHub_step30/portal31")]
import sc_service30 as sc

T = D / "tables"
for p in ("by_study", "cells", "tables", "tables/markers", "tables/source", "tables/breakdown"):
    (D / p).mkdir(exist_ok=True)
genes = {t: j for j, t in enumerate((g.SRC / "genes.txt").read_text().splitlines())}


def save(file, rows, keys=None):
    with file.open("w") as f:
        w = csv.DictWriter(
            f,
            fieldnames=keys or list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        w.writeheader()
        w.writerows(rows)


def median(x, unit=1):
    x = x[np.isfinite(x)]
    return round(float(np.median(x)) * unit, 4) if len(x) else ""


def build(i):
    path = D / "markers/data" / str(i)
    project = json.loads((path / "info.json").read_bytes())["project"]
    with np.load(path / "layout.npz") as f:
        l, a, s = (f[k].astype(int) for k in ["local", "lineage", "subtype"])
    with np.load(g.SRC / "data" / str(i) / "layout.npz") as f:
        raw = f["local"]
        sub = f["subtype"]
        assert np.array_equal(l, g.mapping(i, "local")[raw]) and np.array_equal(
            s, g.mapping(i, "subtype")[sub]
        )
    with np.load(sc.W / "clinical_final" / f"{i}.npz") as f:
        sample = f["sample"]
        mt = f["mt"]
    with np.load(sc.W / "qc" / f"{i}.npz") as f:
        donor = sc.donor46(i, f["donor"])
        ng = f["ng"]
    with np.load(path / "local_agg.npz") as f:
        meas = f["n"]
        hits = f["p"]
    m = json.loads((path / "markers.json").read_bytes())["local"]
    stats = np.load(D / f"markers/stats/{i}_local.npy", mmap_mode="r")
    L, A, S = [g.rows(i, k) for k in ("local", "lineage", "subtype")]
    lk = {old: j for j, row in enumerate(L) for old in row["keys"]}
    n = len(l)
    source = collections.defaultdict(collections.Counter)
    methods = collections.defaultdict(set)
    srcfile = R / f"HiMOHub_step60/tables/source/{i}.tsv"
    if srcfile.exists():
        with srcfile.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                j = lk[r["code"]]
                if int(r["usable"]):
                    source[j][r["label"]] += int(r["n"])
                    methods[j].add(r["source"])
    landmark = np.zeros(n, bool)
    landmark[np.load(path / "anchors.npy")] = True
    totals = np.bincount((l * len(A) + a) * len(S) + s, minlength=len(L) * len(A) * len(S)).reshape(
        len(L), len(A), len(S)
    )
    assert totals.sum() == n
    out = []
    src = []
    markers = []
    counts = []
    composition = []
    for j, v in enumerate(L):
        ix = l == j
        N = v["n"]
        name = v["label"]
        code = "P" + str(j + 1)
        assert ix.sum() == N
        ref = collections.Counter()
        subs = collections.Counter()
        for aa, ss in zip(*np.nonzero(totals[j])):
            x = int(totals[j, aa, ss])
            at = A[aa]["label"]
            st = S[ss]["label"]
            ref[at] += x
            subs[st] += x
            counts.append([name, at, st, x])
            composition.append(
                dict(id=i, project=project, code=code, local=name, lineage=at, subtype=st, n=x)
            )
        assert max(ref.values()) == ref[name]
        second, sn = max(
            ((t, x) for t, x in ref.items() if t != name), key=lambda r: r[1], default=("", 0)
        )
        top, tn = subs.most_common(1)[0]
        support = []
        for row in m:
            if row["label"] != name:
                continue
            k = genes[row["gene"]]
            a1 = int(meas[k, j])
            a0 = int(meas[k].sum()) - a1
            if not a1 or not a0:
                continue
            p1 = 100 * int(hits[k, j]) / a1
            p0 = 100 * (int(hits[k].sum()) - int(hits[k, j])) / a0
            assert abs(p1 - row["pct"]) < 0.1
            support.append([row["gene"], round(p1, 3), round(p0, 3), row["delta"]])
            markers.append(
                dict(
                    id=i,
                    code=code,
                    local=name,
                    gene=row["gene"],
                    n=a1,
                    n_rest=a0,
                    detected_pct=round(p1, 6),
                    rest_pct=round(p0, 6),
                    mean=row["mean"],
                    rest=row["other"],
                    delta=row["delta"],
                    z=float(stats[j, 0, k]),
                    neg_log10_BH_q=float(stats[j, 3, k]),
                )
            )
        for tag, x in source[j].most_common():
            src.append(
                dict(
                    id=i,
                    project=project,
                    code=code,
                    local=name,
                    label=tag,
                    n=x,
                    source=" | ".join(sorted(methods[j])),
                )
            )
        tag, x = source[j].most_common(1)[0] if source[j] else ("", 0)
        fit = int(landmark[ix].sum())
        r = dict(
            id=i,
            project=project,
            code=code,
            label=name,
            n=N,
            atlas=name,
            atlas_n=ref[name],
            atlas_pct=round(100 * ref[name] / N, 3),
            second=second,
            second_n=sn,
            subtype=top,
            subtype_n=tn,
            lineages=len(ref),
            subtypes=len(subs),
            top_markers="|".join(y[0] for y in support[:8]),
            source_label=tag,
            source_n=x,
            source_linked=sum(source[j].values()),
            fit_n=fit,
            extended_n=N - fit,
            median_genes=median(ng[ix]),
            median_mt_pct=median(mt[ix], 100),
            source_method=" | ".join(sorted(methods[j])),
            original_clusters="|".join(v["keys"]),
        )
        for key, vec in [("sample", sample), ("donor", donor)]:
            vec = vec[ix]
            pos = vec[vec > 0]
            r[key + "_n"] = len(np.unique(pos))
            r[key + "_linked"] = len(pos)
        r.update(
            keys=v["keys"],
            labels=source[j].most_common(6),
            support_stats=support[:8],
            has_rank=bool(np.isfinite(stats[j, 0]).any()),
            has_cci=len(L) > 1,
        )
        out.append(r)
    meta = dict(
        id=i,
        project=project,
        n=n,
        clusters=len(L),
        source_clusters=sum(bool(v) for v in source.values()),
        source_profiles=sum(v["source_linked"] for v in out),
    )
    assert meta["source_profiles"] <= n
    (D / f"by_study/{i}.json").write_text(
        json.dumps(
            dict(id=i, n=n, rows=counts, clusters=out, counts=meta),
            allow_nan=False,
            ensure_ascii=False,
            separators=(",", ":"),
        )
    )
    save(T / f"{i}.tsv", out, list(out[0])[:-5])
    save(T / f"breakdown/{i}.tsv", composition)
    save(
        T / f"markers/{i}.tsv",
        markers,
        "id code local gene n n_rest detected_pct rest_pct mean rest delta z neg_log10_BH_q".split(),
    )
    save(T / f"source/{i}.tsv", src, "id project code local label n source".split())
    snames = [r["key"] for r in g.original(i)["subtype"]]
    with gzip.open(D / f"cells/{i}.tsv.gz", "wt", compresslevel=2) as f:
        f.write("cell\tcode\tlocal\tlineage\tsubtype\toriginal_cluster\toriginal_subtype\n")
        for y, (j, k, t, h, o) in enumerate(zip(l, a, s, raw, sub, strict=True)):
            f.write(
                f"HIM{i:03d}-C{y + 1:07d}\t{out[j]['code']}\t{L[j]['label']}\t{A[k]['label']}\t{S[t]['label']}\tL{int(h) + 1}\t{snames[o]}\n"
            )
    return meta


if __name__ == "__main__":
    with multiprocessing.Pool(8) as pool:
        rows = []
        for row in pool.imap(build, range(260)):
            rows.append(row)
            if len(rows) % 20 == 0:
                print(len(rows), flush=True)
    assert sum(r["n"] for r in rows) == 23031807
    save(D / "project_summary.tsv", rows)
    for part in ("", "markers", "source", "breakdown"):
        with (D / ((part or "annotations") + ".tsv")).open("wb") as out:
            for i in range(260):
                with (T / part / f"{i}.tsv").open("rb") as f:
                    if i:
                        next(f)
                    out.write(f.read())
