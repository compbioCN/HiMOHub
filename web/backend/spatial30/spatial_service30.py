"""Read-only spatial API. Parameter values are resolved strictly through the local index."""

from pathlib import Path
from functools import lru_cache
import csv, io, base64, json, re, math
import numpy as np
from scipy.sparse import load_npz

H = Path(__file__).resolve().parent
DATA = H / "data"
read = lambda p: json.loads(p.read_text())
META = {}


def conditions(s):
    alt = {
        "disease": "Disease",
        "Health": "Healthy",
        "healthy": "Healthy",
        "Normal": "Healthy",
        "Lung": "Lung · condition not specified",
        "psoriatic arthritis": "Psoriatic arthritis",
        "Psoriatic Arthritis": "Psoriatic arthritis",
        "Rheumatoid Arthritis": "Rheumatoid arthritis",
        "Crohn's disease": "Crohn disease",
    }
    if s.startswith("Pretreatment atopic"):
        return "Atopic dermatitis · pretreatment"
    return alt.get(s, s)


def reload():
    rows = {}
    for f in DATA.glob("*/result.json"):
        m = read(f)
        m.update(condition=conditions(m["condition"]), image=(f.parent / "tissue.png").exists())
        rows[m["id"]] = m
    META.clear()
    META.update(rows)


reload()


def catalog():
    rows = sorted(META.values(), key=lambda m: (m["tissue"], m["project"], m["id"]))
    projects = []
    for key in dict.fromkeys(s["project"] for s in rows):
        a = [s for s in rows if s["project"] == key]
        z = a[0]
        projects.append(
            dict(
                project=key,
                tissue=z["tissue"],
                unit=z["unit"],
                platform=z["platform"],
                samples=len(a),
                n=sum(s["n"] for s in a),
                images=sum(s["image"] for s in a),
                conditions=sorted(set(s["condition"] for s in a)),
                example=z["id"],
            )
        )
    return dict(projects=projects, samples=rows)


def get_id(q):
    k = q.get("id", "")
    if k not in META:
        raise ValueError("Select a spatial section from the catalogue.")
    return DATA / k, META[k]


@lru_cache(maxsize=10)
def features(k):
    g = np.load(DATA / k / "genes.npy")
    return g, {s.upper(): i for i, s in enumerate(g)}


def lookup(k, s):
    g, d = features(k)
    if s.strip().upper() not in d:
        raise ValueError("Gene unavailable in this panel. Choose a measured feature.")
    return d[s.strip().upper()]


def sparse(p):
    return [np.load(p / (k + ".npy"), mmap_mode="r") for k in ("data", "ind", "ptr")]


def val(p, n, j):
    a, b, c = sparse(p)
    sl = slice(c[j], c[j + 1])
    x = np.zeros(n, "f")
    x[b[sl]] = a[sl]
    return x


def complex_signal(p, dep, g):
    vals = [np.log1p(1e4 * val(p, len(dep), lookup(p.name, k)) / dep) for k in g.split("_")]
    if len(vals) == 1:
        return vals[0]
    out = vals[0].copy()
    for x in vals[1:]:
        out *= x
    return out ** (1 / len(vals))


def channel(p, m, q):
    layer = q.get("layer", "atlas")
    if layer not in ("native", "atlas"):
        raise ValueError("Unknown annotation.")
    t = read(p / "association.json")
    if layer not in t:
        raise ValueError("Native cell labels are unavailable for this material.")
    return layer, t[layer]


def table(p, m, q):
    v = q["view"]
    k = m["id"]
    if v == "association":
        layer, r = channel(p, m, q)
        return dict(layer=layer, **r)
    if v == "reference":
        return read(p / "reference.json")
    if v == "genes":
        g, s = features(k)
        term = q.get("q", "").strip().upper()[:45]
        return dict(genes=[str(g[i]) for name, i in s.items() if name.startswith(term)][:40])
    if v == "svg":
        g, s = features(k)
        with np.load(p / "svg.npz") as h:
            rows = [
                dict(
                    gene=str(g[i]),
                    positive=int(n),
                    I=round(float(I), 7),
                    p=max(1e-300, float(pv)),
                    q=max(1e-300, float(qv)),
                )
                for i, n, I, pv, qv in zip(h["index"], h["freq"], h["I"], h["p"], h["q"])
            ]
        return dict(rows=rows)
    if v == "communication":
        cols = [
            "ligand",
            "receptor",
            "sender_sites",
            "receiver_sites",
            "positive_edges",
            "score",
            "fold",
            "expected",
        ]
        return dict(rows=[dict(zip(cols, r)) for r in read(p / "lr.json")])
    raise ValueError("Unknown spatial analysis.")


def selected(channel, field):
    try:
        return channel["names"].index(field)
    except ValueError:
        raise ValueError("Unknown cell type.")


class PositionView:
    def __init__(self, p):
        self.p = p

    def __enter__(self):
        return self

    def __exit__(self, *_):
        pass

    def __getitem__(self, k):
        return np.load(self.p / ("fast_" + k + ".npy"), mmap_mode="r")


def top_lineage(w):
    best = w[:, 0].copy()
    idx = np.zeros(len(w), dtype="i4")
    for j in range(1, w.shape[1]):
        win = w[:, j] > best
        idx[win] = j
        best[win] = w[win, j]
    idx[best <= 0] = -1
    return idx


def projection(p, m, q, export=False):
    k = m["id"]
    n = m["n"]
    fast = (p / "fast.ok").exists()
    with PositionView(p) if fast else np.load(p / "map.npz") as h:
        coords = h["display"]
        depth = h["depth"]
        rich = h["richness"]
        dim = q.get("layer", "depth")
        title = dim
        labels = []
        extra = {}
        v = None
        if dim == "depth":
            v = depth
            title = "Counts"
        elif dim == "richness":
            v = rich
            title = "Genes detected"
        elif dim == "mt":
            if not m["mt"]:
                raise ValueError("No mitochondrial genes in this panel.")
            v = h["mt"]
            title = "MT (%)"
        elif dim == "domains":
            labels = ["Domain " + str(i + 1) for i in range(m["domains"])]
            v = np.load(p / "domains.npy")
            title = "Spatial domains"
        elif dim == "native" and m["native"]:
            labs, v = np.unique(h["labels"], return_inverse=True)
            labels = labs.tolist()
            title = "Native labels"
        elif dim == "atlas":
            r = read(p / "association.json")["atlas"]
            w = np.load(p / "weights.npy")
            if q.get("cell"):
                v = w[:, selected(r, q["cell"])]
                title = q["cell"] + " · weight"
            else:
                labels = r["names"]
                v = top_lineage(w)
                title = "Top reference"
        elif dim == "gene":
            g = q.get("gene", "").strip()
            if not g:
                with np.load(p / "svg.npz") as z:
                    g = str(features(k)[0][z["index"][0]])
            j = lookup(k, g)
            g = str(features(k)[0][j])
            title = g
            raw = val(p, n, j)
            v = np.log1p(raw * 1.0e4 / depth)
            extra = dict(gene=g, detected=int(np.count_nonzero(raw)), mean=float(v.mean()))
            with np.load(p / "svg.npz") as z:
                ind = np.flatnonzero(z["index"] == j)
                if len(ind):
                    extra.update(
                        I=float(z["I"][ind[0]]),
                        p=max(1e-300, float(z["p"][ind[0]])),
                        q=max(1e-300, float(z["q"][ind[0]])),
                    )
        elif dim == "pair":
            ligand = q.get("ligand", "").upper()
            receptor = q.get("receptor", "").upper()
            if not any((l == ligand and r == receptor) for l, r, *_ in read(p / "lr.json")):
                raise ValueError("Choose an eligible pair in this section.")
            if fast:
                from scipy.sparse import csr_matrix

                G = csr_matrix(tuple(h[k] for k in ["data", "indices", "indptr"]), shape=(n, n))
            else:
                G = load_npz(p / "graph.npz")
            L = complex_signal(p, depth, ligand)
            R = complex_signal(p, depth, receptor)
            v = L * (G @ R) / np.maximum(1, np.diff(G.indptr))
            title = ligand + " → " + receptor
            if not export:
                if m["native"]:
                    names, codes = np.unique(h["labels"], return_inverse=True)
                    names = names.tolist()
                else:
                    w = np.load(p / "weights.npy")
                    names = read(p / "association.json")["atlas"]["names"]
                    codes = top_lineage(w)
                ids = np.flatnonzero((L > 0) & (codes >= 0))
                sub = G[ids].tocoo()
                x = ids[sub.row]
                y = sub.col
                ok = (codes[y] >= 0) & (R[y] > 0)
                link = np.zeros((len(names), len(names)))
                np.add.at(link, (codes[x[ok]], codes[y[ok]]), L[x[ok]] * R[y[ok]])
                total = link.sum()
                top = []
                for im in np.argsort(-link.ravel())[:8]:
                    i, j = np.unravel_index(im, link.shape)
                    if not link[i, j] > 0:
                        break
                    top.append(
                        dict(
                            sender=names[i],
                            receiver=names[j],
                            share=round(100 * link[i, j] / total, 3),
                        )
                    )
                extra["sources"] = top
        else:
            raise ValueError("Select an available map layer.")
        if export:
            return coords, depth, rich, v, labels, title
        box = q.get("box", "")
        chosen = np.arange(n)
        if box:
            rect = np.asarray(box.split(","), float)
            if len(rect) != 4 or not np.isfinite(rect).all():
                raise ValueError("Invalid region.")
            a, b, c, d = rect
            chosen = np.flatnonzero(
                (coords[:, 0] >= a)
                & (coords[:, 0] <= c)
                & (coords[:, 1] >= b)
                & (coords[:, 1] <= d)
            )
        size = len(chosen)
        rng = np.random.default_rng(17)
        ix = chosen if size <= 35000 else np.sort(rng.choice(chosen, 35000, replace=False))
        if labels:
            out = v[ix].astype(int).tolist()
            extra["counts"] = np.bincount(v[v >= 0], minlength=len(labels)).tolist()
        else:
            out = v[ix].astype("d").round(6).tolist()
            full = v[v > 0]
            extra.update(
                max=float(np.max(v)), scale=float(np.quantile(full, 0.98)) if len(full) else 1.0
            )
        if m["image"] and not box:
            extra["histology"] = base64.b64encode((p / "tissue.png").read_bytes()).decode("ascii")
            extra["pixels"] = np.load(p / "image_xy.npy")[ix].round(2).tolist()
        return dict(
            id=k,
            layer=dim,
            n=n,
            region=size,
            xy=coords[ix].round(3).tolist(),
            depth=depth[ix].tolist(),
            rich=rich[ix].tolist(),
            values=out,
            title=title,
            labels=labels,
            **extra,
        )


def query(q):
    v = q.get("view", "list")
    if v == "list":
        return catalog()
    p, m = get_id(q)
    if v == "network":
        return networks(p, m, q)
    if v == "info":
        return dict(**m, labels=read(p / "association.json")["atlas"]["names"])
    if v == "map":
        return projection(p, m, q)
    return table(p, m, q)


def chunks(f):
    with f.open("rb") as h:
        while data := h.read(512 * 1024):
            yield data


def tsv(rows):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    for r in rows:
        w.writerow(r)
        if buf.tell() > 65536:
            yield buf.getvalue().encode()
            buf.seek(0)
            buf.truncate()
    if buf.tell():
        yield buf.getvalue().encode()


def download(q):
    p, m = get_id(q)
    k = m["id"]
    v = q.get("view", "matrix")
    if v == "matrix":
        f = p / "HiMOHub.zip"
        if not f.exists():
            raise ValueError("This matrix is being packed. Please retry shortly.")
        return f"HiMOHub_{k}.zip", "application/zip", chunks(f)
    if v == "map":
        xy, dep, rich, val, labels, name = projection(p, m, q, True)

        def rows():
            yield ["X", "Y", "counts", "detected_genes", name]
            for (x, y), a, b, c in zip(xy, dep, rich, val):
                yield [
                    x,
                    y,
                    a,
                    b,
                    labels[int(c)] if labels and c >= 0 else "" if labels else float(c),
                ]
    elif v in ("svg", "communication"):
        data = table(p, m, q)["rows"]

        def rows():
            if data:
                yield list(data[0])
            for r in data:
                yield list(r.values())
    elif v == "network":
        data = networks(p, m, q)

        def rows():
            yield ["sender", "receiver", "pairs", "strength"]
            for i, a in enumerate(data["names"]):
                for j, b in enumerate(data["names"]):
                    yield [a, b, data["count"][i][j], data["strength"][i][j]]
    elif v == "association":
        data = table(p, m, q)

        def rows():
            yield ["type_1", "type_2", "pearson_r", "adjacency_fold"]
            for i, a in enumerate(data["names"]):
                for j, b in enumerate(data["names"]):
                    yield [a, b, data["r"][i][j], data["fold"][i][j]]
    else:
        raise ValueError("Unknown spatial download.")
    return f"HiMOHub_{k}_{v}.tsv", "text/tab-separated-values", tsv(rows())


@lru_cache(maxsize=1)
def kegg():
    out = {}
    for line in (H.parent / "extra30/sources/c2.cp.kegg_legacy.gmt").read_text().splitlines():
        key, url, *genes = line.split("\t")
        if not any(
            word in key
            for word in (
                "SIGNALING",
                "INTERACTION",
                "ADHESION",
                "JUNCTION",
                "MIGRATION",
                "FOCAL_ADHESION",
            )
        ):
            continue
        out[key] = (url, set(genes))
    return out


def networks(p, m, q):
    if not (p / "network.npz").exists():
        raise ValueError("This section has no interaction matrix.")
    with np.load(p / "network.npz") as f:
        names = f["names"].tolist()
        vals = f["vals"]
    pairs = read(p / "lr.json")
    pathways = {}
    keep = {}
    syms = [set(a.split("_") + b.split("_")) for a, b, *_ in pairs]
    for pathway, (url, genes) in kegg().items():
        indices = [i for i, g in enumerate(syms) if g.issubset(genes)]
        if indices:
            pathways[pathway] = len(indices)
            keep[pathway] = indices
    key = q.get("pathway", "")
    if key and key not in pathways:
        raise ValueError("Pathway not detected here.")
    idx = keep.get(key, list(range(len(pairs))))
    v = vals[idx].astype("d")
    count = (v > 0).sum(0)
    strength = v.sum(0)
    send = q.get("sender", "")
    receive = q.get("receiver", "")
    if (send and send not in names) or (receive and receive not in names):
        raise ValueError("Unknown network lineage.")
    coeff = (
        v[
            :,
            names.index(send) if send else slice(None),
            names.index(receive) if receive else slice(None),
        ]
        .reshape(len(idx), -1)
        .sum(1)
    )
    best = [
        dict(ligand=pairs[idx[j]][0], receptor=pairs[idx[j]][1], value=float(coeff[j]))
        for j in np.argsort(-coeff)[:15]
        if coeff[j] > 0
    ]
    return dict(
        names=names,
        strength=strength.tolist(),
        count=count.tolist(),
        pathways=pathways,
        selected=len(idx),
        best=best,
        reference=kegg()[key][0] if key else "",
    )
