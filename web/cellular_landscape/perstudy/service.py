"""Offline deterministic study results plus live project-specific sparse gene queries."""

import numpy as np
import csv, json, re
from functools import lru_cache
from pathlib import Path

H = Path(__file__).resolve().parent
_DISPLAY = json.loads((H / "subtype_index.json").read_text())
_STUDIES = json.loads((H / "studies.json").read_text())
_GENES = (H / "genes.txt").read_text().splitlines()
_GENEMAP = {g.upper(): j for j, g in enumerate(_GENES)}
_COVER = np.load(H / "cover.npy", mmap_mode="r")
_UNITS = [[] for _ in _STUDIES]
with (H / "units.tsv").open() as f:
    for i, r in enumerate(csv.DictReader(f, delimiter="\t")):
        if int(r["keep"]):
            _UNITS[int(r["id"])].append((i, int(r["local"]), int(r["keep"])))


def path(i):
    return H / "data" / str(i)


@lru_cache(maxsize=265)
def info(i):
    r = json.loads((path(i) / "info.json").read_text())
    for x, tag in zip(r["fields"]["subtype"], _DISPLAY["projects"][i]["subtypes"], strict=True):
        x.update(tag)
    for x in r["fields"]["lineage"]:
        x["color"] = _DISPLAY["classes"][x["label"]]
    return r


@lru_cache(maxsize=16)
def preview(i, k):
    n = _STUDIES[i]["n"]
    take = min(n, 30000)
    ix = (
        np.sort(np.random.default_rng(101 + i).choice(n, take, replace=False))
        if take < n
        else np.arange(n)
    )
    with np.load(path(i) / "layout.npz") as f:
        x = f["x"][ix]
        y = f["y"][ix]
        c = f[k][ix]
    return ix, x, y, c


def parse(args):
    raw = list(
        dict.fromkeys(v.upper() for v in re.split(r"[,\s]+", args.get("gene", "").strip()) if v)
    )
    if len(raw) > 8:
        raise ValueError("Please query at most eight genes.")
    unknown = [v for v in raw if v not in _GENEMAP]
    if unknown:
        raise ValueError("Unknown gene symbol: " + unknown[0][:80])
    return [_GENEMAP[v] for v in raw]


def values(i, idx):
    V = np.zeros((_STUDIES[i]["n"], len(idx)), "f")
    if not idx:
        return V
    for u, offset, n in _UNITS[i]:
        folder = path(i) / str(u)
        sub = V[offset : offset + n]
        ptr = np.load(folder / "ptr.npy", mmap_mode="r")
        data = np.load(folder / "value.npy", mmap_mode="r")
        rr = np.load(folder / "row.npy", mmap_mode="r")
        for j, g in enumerate(idx):
            if not _COVER[u, g]:
                sub[:, j] = np.nan
                continue
            s = slice(ptr[g], ptr[g + 1])
            sub[rr[s], j] = data[s]
    return V


def report(i, group, idx, labels):
    if group in ["local", "lineage", "subtype"]:
        with np.load(path(i) / (group + "_agg.npz")) as z:
            N = z["n"][idx]
            P = z["p"][idx]
            S = z["s"][idx]
    else:
        with np.load(path(i) / "layout.npz") as z:
            codes = z[group]
        V = values(i, idx)
        N = []
        P = []
        S = []
        for x in V.T:
            ok = np.isfinite(x)
            N.append(np.bincount(codes[ok], minlength=len(labels)))
            P.append(np.bincount(codes[x > 0], minlength=len(labels)))
            S.append(np.bincount(codes[ok], weights=x[ok], minlength=len(labels)))
        N, P, S = map(np.asarray, (N, P, S))
    return [
        dict(
            label=lab,
            gene=_GENES[g],
            mean=round(float(S[j, k] / N[j, k]), 5) if N[j, k] else None,
            pct=round(float(P[j, k] * 100 / N[j, k]), 3) if N[j, k] else None,
            n=int(N[j, k]),
        )
        for j, g in enumerate(idx)
        for k, lab in enumerate(labels)
    ]


_ALIAS = {"Astrocyte inflammatory response": "CHI3L2-associated response"}
_SIGNATURES = {
    _ALIAS.get(k, k): v for k, v in json.loads((H / "signatures.json").read_text()).items()
}


@lru_cache(maxsize=265)
def programs(i):
    cover = _COVER[[u for u, _, _ in _UNITS[i]]].all(axis=0)
    res = {}
    for name, genes in _SIGNATURES.items():
        g = [
            _GENEMAP[s.upper()]
            for s in genes
            if s.upper() in _GENEMAP and cover[_GENEMAP[s.upper()]]
        ]
        if len(g) >= 0.8 * len(genes):
            res[name] = g
    return res


def program_table(i, group, labels):
    if group not in ("local", "lineage", "subtype"):
        raise ValueError("Select local, lineage or subtype for program scores.")
    rows = []
    pr = programs(i)
    with np.load(path(i) / (group + "_agg.npz")) as f:
        S = f["s"]
        N = f["n"]
        for name, idx in pr.items():
            mu = S[idx].astype("d").sum(0) / N[idx[0]] / len(idx)
            for k, l in enumerate(labels):
                rows.append(
                    dict(
                        name=name,
                        label=l,
                        mean=round(float(mu[k]), 6),
                        n=int(N[idx[0], k]),
                        genes=len(idx),
                        total=len(_SIGNATURES[name]),
                        representatives=" | ".join(_GENES[g] for g in idx[:6]),
                    )
                )
    return dict(ready=True, id=i, rows=rows, available=len(pr), total=len(_SIGNATURES))


def score(i, idx):
    # Exclude rows where any requested gene was not measured. Shared genes are measured in all project units for fixed programs.
    out = np.empty(_STUDIES[i]["n"], "f")
    for u, start, count in _UNITS[i]:
        v = out[start : start + count]
        folder = path(i) / str(u)
        if not _COVER[u, idx].all():
            v[:] = np.nan
            continue
        ptr = np.load(folder / "ptr.npy", mmap_mode="r")
        data = np.load(folder / "value.npy", mmap_mode="r")
        rr = np.load(folder / "row.npy", mmap_mode="r")
        v[:] = 0
        for g in idx:
            s = slice(ptr[g], ptr[g + 1])
            v[rr[s]] += data[s]
    out /= len(idx)
    return out


def violin(i, group, labels, title, idx):
    v = score(i, idx)
    with np.load(path(i) / "layout.npz") as f:
        codes = f[group]
    valid = np.isfinite(v)
    hi = max(0.0001, float(v[valid].max())) if valid.any() else 1.0
    rows = []
    for j, l in enumerate(labels):
        x = v[(codes == j) & valid]
        n = len(x)
        q = np.quantile(x, [0.25, 0.5, 0.75]).round(5).tolist() if n else [None] * 3
        rows.append(
            dict(
                label=l,
                gene=title,
                mean=round(float(x.mean(dtype="d")), 5) if n else None,
                n=n,
                pct=round(100 * int((x > 0).sum()) / n, 3) if n else None,
                q25=q[0],
                q50=q[1],
                q75=q[2],
                hist=np.histogram(x, bins=32, range=(0, hi))[0].tolist(),
            )
        )
    return dict(ready=True, id=i, rows=rows, maximum=hi)


def query(args):
    view = args.get("view", "info")
    if view == "status":
        ids = [s["id"] for s in _STUDIES if (path(s["id"]) / "info.json").exists()]
        return dict(
            total=len(_STUDIES),
            ready=len(ids),
            ids=ids,
            profiles=sum(_STUDIES[i]["n"] for i in ids),
        )
    try:
        i = int(args.get("id", ""))
    except (TypeError, ValueError):
        raise ValueError("Use a valid study number.")
    if not 0 <= i < len(_STUDIES):
        raise ValueError("Unknown study.")
    if not (path(i) / "info.json").exists():
        return dict(ready=False, **_STUDIES[i])
    r = info(i)
    if view == "info":
        return dict(r, programs=list(programs(i)))
    if view == "hvg":
        with np.load(path(i) / "genes.npz") as g:
            v = g["hvg"]
            sc = g["score"]
            mean = g["sum"]
            n = g["measured"]
            pos = g["detect"]
            return dict(
                ready=True,
                id=i,
                rows=[
                    dict(
                        gene=_GENES[j],
                        score=round(float(sc[j]), 4),
                        mean=round(float(mean[j] / n[j]), 4),
                        pct=round(float(pos[j] / n[j] * 100), 2),
                        n=int(n[j]),
                    )
                    for j in v
                ],
            )
    group = args.get("group", "local")
    if group not in r["fields"]:
        raise ValueError("Unknown grouping variable.")
    labels = [v["label"] for v in r["fields"][group]]
    if view == "markers":
        if group not in ["local", "lineage", "subtype"]:
            raise ValueError("Markers are available for local, lineage or subtype.")
        rows = json.loads((path(i) / "markers.json").read_text())[group]
        if group == "subtype":
            counts = _DISPLAY["projects"][i]["markers"]
            tags = (label for label, n in zip(labels, counts, strict=True) for _ in range(n))
            for x, lab in zip(rows, tags, strict=True):
                x["label"] = lab
        return dict(ready=True, id=i, rows=rows)
    if view == "programs":
        return program_table(i, group, labels)
    idx = parse(args)
    prog = args.get("program", "").strip()
    prog = _ALIAS.get(prog, prog)
    if prog:
        if idx:
            raise ValueError("Select either a program or gene symbols.")
        if prog not in programs(i):
            raise ValueError(
                "Program unavailable. At least 80% of the genes must be measured in all study units."
            )
        idx = programs(i)[prog]
    title = prog or ", ".join(_GENES[x] for x in idx)
    if view == "violin":
        if not idx:
            raise ValueError("Enter a gene or program.")
        return violin(i, group, labels, title, idx)
    if view == "expression":
        if not idx:
            raise ValueError("Enter up to eight genes.")
        return dict(ready=True, id=i, rows=report(i, group, idx, labels))
    if view == "map":
        ix, x, y, k = preview(i, group)
        v = []
        measured = None
        if idx:
            W = score(i, idx)
            measured = int(np.isfinite(W).sum())
            v = [round(float(t), 4) if np.isfinite(t) else None for t in W[ix]]
        return dict(
            ready=True,
            id=i,
            x=x.astype("d").round(4).tolist(),
            y=y.astype("d").round(4).tolist(),
            group=k.tolist(),
            labels=labels,
            counts=[z["n"] for z in r["fields"][group]],
            values=v,
            n=r["n"],
            shown=len(ix),
            measured=measured,
            gene=title,
        )
    raise ValueError("Choose info, markers, hvg, map, expression or status.")
