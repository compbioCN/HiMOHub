"""Custom per-profile signatures on the cellular landscape named profiles, using fixed gene sets."""

from pathlib import Path
import json, re
import numpy as np
from urllib.parse import urlencode
from perstudy import service as sc

W = Path(__file__).resolve().parents[1]
A = W / "sc30"
assert sum(t["n"] for t in sc._STUDIES) == 23031807


def parse(d):
    if len(urlencode(d)) > 4400:
        raise ValueError("Shorten the gene list to fit the request limit.")
    i = int(d.get("id", "-1"))
    if not 0 <= i < len(sc._STUDIES):
        raise ValueError("Choose a valid study.")
    method = d.get("method", "mean")
    if method not in ("mean", "median"):
        raise ValueError("Choose mean or median.")
    names = list(dict.fromkeys(s.upper() for s in re.split(r"[\s,;]+", d.get("gene", "")) if s))
    if not 1 <= len(names) <= 128:
        raise ValueError("Use 1 to 128 distinct gene symbols.")
    if any(not re.fullmatch("[A-Z0-9_.-]{1,60}", s) for s in names):
        raise ValueError("Use gene symbols only, separated by spaces, commas or newlines.")
    group = d.get("group", "lineage")
    if group not in sc.info(i)["fields"] and group not in (
        "donor",
        "unit",
        "reference",
        "sample",
        "sex",
        "general",
    ):
        raise ValueError("Unknown annotation.")
    return i, group, method, names


def labels(i, k):
    f = sc.info(i)["fields"]
    if k in f or k == "general":
        with np.load(sc.path(i) / "layout.npz") as z:
            c = z["lineage" if k == "general" else k]
        if k == "general":
            from browse30 import parent

            names, ix = np.unique([parent[x["label"]] for x in f["lineage"]], return_inverse=True)
            return names.tolist(), ix[c]
        return [x["label"] for x in f[k]], c
    if k == "unit":
        return [f"U{j + 1:04d}" for j, _ in enumerate(sc._UNITS[i])], np.repeat(
            np.arange(len(sc._UNITS[i])), [n for _, _, n in sc._UNITS[i]]
        )
    if k in ("donor", "reference"):
        with np.load(A / "qc" / f"{i}.npz") as z:
            c = z[k]
    else:
        with np.load(A / "clinical_final" / f"{i}.npz") as z:
            c = z[k]
    if k == "reference":
        names = [
            x.replace("_", " ").capitalize() if x and x != "unassigned" else "Not classified"
            for x in json.loads((A / "qc/labels.json").read_text())
        ]
        lookup, inv = np.unique(names, return_inverse=True)
        names = lookup.tolist()
        c = inv[c]
    elif k == "sex":
        names = ["Not reported", "Female", "Male"]
    else:
        names = ["Not linked"] + [
            f"HIM{i:03d}-{k[0].upper()}{j:05d}" for j in range(1, int(c.max()) + 1)
        ]
    used, codes = np.unique(c, return_inverse=True)
    return [names[j] for j in used], codes


def median(i, idx):
    out = np.full(sc._STUDIES[i]["n"], np.nan, "f")
    for u, start, n in sc._UNITS[i]:
        if not sc._COVER[u, idx].all():
            continue
        p = sc.path(i) / str(u)
        ptr, v, rr = [np.load(p / (t + ".npy"), mmap_mode="r") for t in ["ptr", "value", "row"]]
        cols = [(rr[ptr[j] : ptr[j + 1]], v[ptr[j] : ptr[j + 1]]) for j in idx]
        for a in range(0, n, 32768):
            b = min(n, a + 32768)
            x = np.zeros((b - a, len(cols)), "f")
            for j, (rows, vals) in enumerate(cols):
                keep = (rows >= a) & (rows < b)
                x[rows[keep] - a, j] = vals[keep]
            out[start + a : start + b] = np.median(x, axis=1, overwrite_input=True)
    return out


def scores(d):
    i, k, method, names = parse(d)
    units = sc._UNITS[i]
    genes = []
    idx = []
    n = sc._STUDIES[i]["n"]
    for s in names:
        j = sc._GENEMAP.get(s)
        count = sum(m for u, _, m in units if j is not None and sc._COVER[u, j])
        if count:
            idx.append(j)
        genes.append(
            dict(
                symbol=sc._GENES[j] if j is not None else s,
                measured=count,
                status="Unknown symbol"
                if j is None
                else "Absent"
                if not count
                else "Complete"
                if count == n
                else "Partial",
            )
        )
    ok = sum(m for u, _, m in units if len(idx) == len(names) and sc._COVER[u, idx].all())
    meta = dict(id=i, n=n, method=method, annotation=k, coverage=genes, measured=ok)
    if not ok:
        return meta, None, None, None
    v = (sc.score if method == "mean" else median)(i, idx)
    labs, c = labels(i, k)
    return meta, labs, c, v


def compare(d):
    i, k, m, names = parse(d)
    if m != "mean":
        raise ValueError("Cross-study comparison uses profile means.")
    from browse30 import data, labels as groups

    genes = [sc._GENEMAP.get(s) for s in names]
    if None in genes:
        raise ValueError("Choose indexed symbols for cross-study comparison.")
    rows = []
    eligible = []
    for j, (pr, level, label, n) in enumerate(groups):
        if level != "lineage":
            continue
        tissue = sc.info(pr)["fields"]["tissue"]
        if len(tissue) != 1 or tissue[0]["label"] == "Not reported":
            continue
        eligible.append((j, pr, tissue[0]["label"], label, n))
    z = data[np.ix_(genes, [t[0] for t in eligible])]
    means = z[:, :, 0].mean(axis=0, dtype="d")
    full = z[:, :, 1].min(axis=0)
    for a, (_, pr, tissue, label, n) in enumerate(eligible):
        if int(full[a]) == n:
            rows.append(
                dict(
                    project=sc._STUDIES[pr]["project"],
                    id=pr,
                    tissue=tissue,
                    lineage=label,
                    n=n,
                    score=float(means[a] / n),
                )
            )
    return dict(rows=rows)


def query(d):
    if d.get("view") == "compare":
        return compare(d)
    meta, labs, c, v = scores(d)
    if v is None:
        return meta
    i = meta["id"]
    ix, x, y, _ = sc.preview(i, "lineage")
    counts = np.bincount(c, minlength=len(labs))
    title = meta["method"].capitalize() + " signature"
    meta["map"] = dict(
        id=i,
        x=x.astype("d").round(4).tolist(),
        y=y.astype("d").round(4).tolist(),
        group=c[ix].tolist(),
        labels=labs,
        counts=counts.tolist(),
        values=[round(float(z), 5) if np.isfinite(z) else None for z in v[ix]],
        gene=title,
        n=len(v),
        measured=meta["measured"],
        shown=len(ix),
    )
    hi = max(0.0001, float(np.nanmax(v)))
    ok = np.isfinite(v)
    codes = c[ok]
    values = v[ok]
    order = np.argsort(codes, kind="stable")
    bins = np.bincount(codes, minlength=len(labs))
    rows = []
    for j, s in enumerate(np.split(values[order], np.cumsum(bins)[:-1])):
        q = np.quantile(s, [0.25, 0.5, 0.75]).round(6).tolist() if len(s) else [None] * 3
        rows.append(
            dict(
                label=labs[j],
                n=len(s),
                profiles=int(counts[j]),
                mean=round(float(s.mean(dtype="d")), 6) if len(s) else None,
                q25=q[0],
                q50=q[1],
                q75=q[2],
                hist=np.histogram(s, bins=32, range=(0, hi))[0].tolist(),
            )
        )
    return dict(**meta, rows=rows, maximum=hi)


def download(d):
    meta, labs, c, v = scores(d)
    if v is None:
        raise ValueError("No profiles cover the complete signature.")
    i = meta["id"]

    def gen():
        safe = [
            ("'" if s.startswith(("=", "+", "@", "-")) else "") + re.sub(r"[\r\n\t]", " ", s)
            for s in labs
        ]
        head = meta["method"] + "(" + ",".join(x["symbol"] for x in meta["coverage"]) + ")"
        yield ("cell\t" + meta["annotation"] + "\t" + head + "\n").encode()
        buf = []
        for j, (k, x) in enumerate(zip(c, v)):
            value = f"{x:.9g}" if np.isfinite(x) else "NA"
            buf.append(f"HIM{i:03d}-C{j + 1:07d}\t{safe[k]}\t{value}\n")
            if len(buf) >= 4096:
                yield "".join(buf).encode()
                buf = []
        if buf:
            yield "".join(buf).encode()

    return (
        f"HiMOHub_{i}_{meta['method']}_{meta['annotation']}_signature.tsv",
        "text/tab-separated-values",
        gen(),
    )
