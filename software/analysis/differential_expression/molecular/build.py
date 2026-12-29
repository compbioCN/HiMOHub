"""Per-table evidence summaries, rank profiles and exact symbol lookup. No pooling of sample rows."""

from pathlib import Path
from collections import Counter
from multiprocessing import get_context
import numpy as np, pandas as pd, json, sys, os, re, traceback
from scipy.stats import rankdata

H = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(H))
from omics import service as srv

R = H / "molecular"
families = {
    s["name"]: s["genes"].split("|")
    for s in pd.read_table(H / "landscape/catalog.tsv").to_dict("records")
}
anno = pd.read_table(
    H.parent / "assay_comparisons/methyl/autosome.tsv", keep_default_na=False
).set_index("probe")
genes = anno.symbol.where(anno.symbol.str.fullmatch("[A-Za-z0-9_.-]+"), "")


def fmt(x):
    return x.decode(errors="replace") if isinstance(x, bytes) else str(x)


def num(x):
    return float(x) if np.isfinite(x) else None


def process(task):
    i, m = task
    k = m["key"]
    d = R / "results" / (k + ".json")
    idx = R / "search" / (k + ".npy")
    if d.is_file() and idx.is_file() and "--again" not in sys.argv:
        return
    try:
        with np.load(srv.file(k), allow_pickle=False) as z:
            fields = z.files
            n = m["rows"]
            a = m["assay"]
            comp = "effect" in fields and "q" in fields
            col = next(
                x
                for x in [
                    "effect",
                    "h4",
                    "p_min",
                    "mean",
                    "mean_cpm",
                    "median_clr",
                    "shannon",
                    "mean_percent",
                    "p",
                ]
                if x in fields
            )
            v = z[col].astype(float)
            assert len(v) == n
            if col in ["p_min", "p"]:
                v = np.where(np.isfinite(v), -np.log10(np.clip(v, 1e-300, 1)), np.nan)
            good = np.isfinite(v)
            ids = z[next(x for x in ("probe", "feature", "gene", "marker") if x in fields)]
            tags = z["gene"] if "gene" in fields else np.full(n, b"")
            q = (
                z["q_recomputed"]
                if "q_recomputed" in fields
                else z["q"]
                if comp
                else np.full(n, np.nan)
            )
            sig = (q < 0.05) & good
            groups = []
            if m["source"] == "meth":
                ix = anno.index.get_indexer(ids.astype("U"))
                ok = ix >= 0
                tags = np.where(ok, genes.values[ix], "").astype("S")
                for axis in ["region", "island"]:
                    lab = anno[axis].values[ix]
                    for label in np.unique(lab[ok]):
                        sel = ok & (lab == label) & good
                        if sel.sum() > 0:
                            groups.append(
                                dict(
                                    domain=axis,
                                    name=label,
                                    n=int(sel.sum()),
                                    higher=int((sel & sig & (v > 0)).sum()),
                                    lower=int((sel & sig & (v < 0)).sum()),
                                    median=num(np.median(v[sel])),
                                )
                            )
            for axis in ["cell_label", "chain", "lineage", "chr"]:
                if axis in fields:
                    f = z[axis]
                    for name in np.unique(f):
                        sel = (f == name) & good
                        if sel.sum() > 0:
                            groups.append(
                                dict(
                                    domain=axis,
                                    name=fmt(name),
                                    n=int(sel.sum()),
                                    higher=None,
                                    lower=None,
                                    median=num(np.median(v[sel])),
                                )
                            )
            h = dict(
                key=k,
                project=m["project"],
                assay=a,
                field={"p": "−log10 P", "p_min": "−log10 minimum variant P"}.get(col, col),
                count=int(good.sum()),
                groups=groups,
                quantiles=[],
                profile=[],
                top=[],
                positive=[],
                negative=[],
                mapped=0,
            )
            if comp:
                h.update(
                    up=int((sig & (v > 0)).sum()),
                    down=int((sig & (v < 0)).sum()),
                    qcol="q_recomputed" if "q_recomputed" in fields else "q",
                )
            if good.any():
                h["quantiles"] = np.quantile(v[good], [0, 0.05, 0.25, 0.5, 0.75, 0.95, 1]).tolist()

                def row(j):
                    return dict(
                        feature=fmt(ids[j]),
                        gene=fmt(tags[j]),
                        value=num(v[j]),
                        q=num(q[j]),
                        index=int(j),
                    )

                if comp:
                    for mask, colname in [(sig & (v > 0), "positive"), (sig & (v < 0), "negative")]:
                        sub = np.flatnonzero(mask)
                        take = sub[np.argsort(q[sub], kind="stable")[:20]]
                        h[colname] = [row(j) for j in take]
                else:
                    sub = np.flatnonzero(good)
                    take = sub[np.argsort(-v[sub], kind="stable")[:24]]
                    h["top"] = [row(j) for j in take]
            # One record per directly identified gene. Keep the original row index for exact retrieval.
            sel = good & (tags != b"") & (tags != b"-")
            uniq = (
                pd.DataFrame({"gene": tags[sel], "value": v[sel], "row": np.flatnonzero(sel)})
                .groupby("gene", sort=False)
                .agg(value=("value", "median"), row=("row", "first"), records=("row", "size"))
            )
            h["mapped"] = len(uniq)
            out = np.empty(
                len(uniq),
                dtype=[
                    ("gene", "S60"),
                    ("table", "u2"),
                    ("row", "u4"),
                    ("n", "u4"),
                    ("median", "f8"),
                ],
            )
            out["gene"] = np.char.upper(uniq.index.to_numpy().astype("S60"))
            out["table"] = i
            out["row"] = uniq.row
            out["n"] = uniq.records
            out["median"] = uniq.value
            np.save(idx, out)
            if len(uniq) >= 50:
                r = dict(
                    zip(
                        (fmt(z) for z in uniq.index), 100 * (rankdata(uniq.value) - 0.5) / len(uniq)
                    )
                )
                for name, gs in families.items():
                    seen = [g for g in gs if g in r]
                    if len(seen) < 5 or len(seen) < 0.5 * len(gs):
                        continue
                    h["profile"].append(
                        dict(
                            name=name,
                            size=len(gs),
                            overlap=len(seen),
                            rank=float(np.mean([r[g] for g in seen])),
                            genes=sorted(seen, key=r.get, reverse=True),
                        )
                    )
                h["profile"].sort(key=lambda t: -t["rank"])
            temp = d.with_suffix(".tmp")
            temp.write_text(
                json.dumps(h, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
            )
            temp.replace(d)
    except Exception:
        print("ERROR", k, traceback.format_exc(), flush=True)


if __name__ == "__main__":
    tasks = list(enumerate(srv.allrows))
    with get_context("fork").Pool(6) as pool:
        for j, _ in enumerate(pool.imap_unordered(process, tasks, chunksize=4)):
            if not (j + 1) % 200:
                print("Processed", j + 1, flush=True)
    arr = []
    summary = []
    labels = []
    rows = []
    for i, t in tasks:
        k = t["key"]
        labels.append(k)
        d = R / "results" / (k + ".json")
        if not d.is_file():
            print("missing", k)
            continue
        h = json.loads(d.read_text())
        a = np.load(R / "search" / (k + ".npy"))
        assert not len(a) or a["table"][0] == i
        arr.append(a)
        rows.extend(
            dict(
                key=k,
                project=t["project"],
                assay=t["assay"],
                **{x: y for x, y in data.items() if x != "genes"},
            )
            for data in h["profile"]
        )
        summary.append(
            dict(
                **{
                    l: h.get(l)
                    for l in ["key", "project", "assay", "field", "count", "mapped", "up", "down"]
                },
                groups=len(h["groups"]),
                programs=len(h["profile"]),
            )
        )
    df = pd.DataFrame(summary)
    print(
        len(df),
        df["count"].sum(),
        df.mapped.sum(),
        df.programs.sum(),
        (df.programs > 0).sum(),
        flush=True,
    )
    df.to_csv(R / "catalog.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(R / "fingerprints.tsv.gz", sep="\t", index=False)
    a = np.concatenate(arr)
    del arr
    order = np.argsort(a["gene"], kind="stable")
    aa = a[order]
    del a, order
    loc = np.r_[0, np.flatnonzero(aa["gene"][1:] != aa["gene"][:-1]) + 1, len(aa)]
    np.save(R / "symbol.npy", aa["gene"][loc[:-1]])
    np.save(R / "loc.npy", loc)
    out = np.empty(len(aa), dtype=[("table", "u2"), ("row", "u4"), ("n", "u4"), ("median", "f8")])
    for c in out.dtype.names:
        out[c] = aa[c]
    np.save(R / "lookup.npy", out)
    (R / "keys.json").write_text(json.dumps(labels))
    print("symbols", len(loc) - 1, flush=True)
