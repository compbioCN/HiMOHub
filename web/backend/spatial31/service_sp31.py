"""Read-only advanced maps. All tracks are selected through the frozen section index."""

from pathlib import Path
import json, io, csv
import numpy as np
import spatial_service30 as old
import linked_service

H = Path(__file__).resolve().parent
D = H / "data"
S = H / "sections"
read = lambda f: json.loads(f.read_text())


def install():
    """Activate the extended index for both original and new spatial views."""
    old.DATA = S
    old.reload()
    old.features.cache_clear()


def get(d):
    k = d.get("id", "")
    if k not in old.META or not (D / k / "manifest.json").exists():
        raise ValueError("Choose an indexed section.")
    return D / k, S / k, read(D / k / "manifest.json")


def index(d, name, n):
    i = int(d.get(name, "0"))
    if not 0 <= i < n:
        raise ValueError("Selection unavailable in this section.")
    return i


def tracks(p, m, kind, j):
    n = m["n"]
    fam = kind == "family"
    if fam:
        offset = np.load(p / "familyptr.npy")
    else:
        with np.load(p / "tracks.npz") as z:
            offset = z["ptr"]
    a, b = map(int, offset[j : j + 2])
    stride = 12 if fam else 13
    count = b - a
    with (p / ("family.bin" if fam else "track.bin")).open("rb") as f:
        f.seek(a * stride)
        buf = f.read(count * stride)
    ix = np.frombuffer(buf, "i4", count)
    v = np.zeros((3, n), "f")
    v[:2, ix] = np.frombuffer(buf, "f4", count * 2, offset=count * 4).reshape(2, -1)
    if not fam:
        v[2, ix] = np.frombuffer(buf, "u1", count, offset=count * 12)
    return v


def links(p, m):
    with np.load(p / "tracks.npz") as z:
        pair = z["names"].tolist()
        sc = z["score"].tolist()
        ex = z["expected"].tolist()
        pv = z["p"].tolist()
        q = z["q"].tolist()
        sd = z["sd"] * (2 * old.META[m["id"]]["edges"])
    with np.load(p / "roles.npz") as z:
        family = z["family"].tolist()
    return [
        dict(
            i=j,
            ligand=a,
            receptor=b,
            family=family[j] or None,
            score=sc[j],
            expected=ex[j],
            p=pv[j] if sd[j] > 1e-5 else None,
            q=q[j] if sd[j] > 1e-5 else None,
        )
        for j, (a, b) in enumerate(pair)
    ]


def role(p, m, d):
    j = index(d, "family", len(m["families"]))
    with np.load(p / "roles.npz") as z:
        x = z["R"]
        f = z["family"].tolist()
    names = m["names"]
    incoming = x[:, :, :, 0].sum(1)
    outgoing = x[:, :, :, 0].sum(2)
    k = m["id"]
    h = m["families"][j]["name"]
    rows = old.read(S / k / "lr.json")
    idx = [a for a in range(len(rows)) if j == 0 or f[a] == h]
    return dict(
        index=j,
        names=names,
        centers=m["centers"],
        counts=m["counts"],
        strength=x[j, :, :, 0].tolist(),
        pairs=x[j, :, :, 1].astype(int).tolist(),
        incoming=incoming.tolist(),
        outgoing=outgoing.tolist(),
        genes=sorted(set(g for a in idx for g in "_".join(rows[a][:2]).split("_"))),
        members=[dict(i=a, ligand=rows[a][0], receptor=rows[a][1], score=rows[a][5]) for a in idx],
    )


def region(p, m, d):
    j = index(d, "domain", len(m["domains"]))
    names = np.load(S / m["id"] / "genes.npy")
    with np.load(p / "region.npz") as z:
        idx = z["gene"]
        st = z["stats"][j]
    labels = names[idx].tolist()
    return dict(index=j, names=labels, values=st.round(6).astype("d").round(6).tolist())


def mapdata(p, s, m, d, export=False):
    k = m["id"]
    n = m["n"]
    kind = d.get("kind", "mix")
    if (s / "fast.ok").exists():
        xy = np.load(s / "fast_display.npy", mmap_mode="r")
    else:
        with np.load(s / "map.npz") as z:
            xy = z["display"]
    if kind == "mix":
        a = np.load(s / "weights.npy", mmap_mode="r")
        titles = m["names"]
    elif kind == "domain":
        a = (np.load(s / "domains.npy") + 1)[:, None]
        titles = ["Domain"]
    elif kind in ("pair", "family"):
        j = index(d, kind, m["pairs"] if kind == "pair" else len(m["families"]))
        a = tracks(p, m, kind, j).T
        titles = ["Outgoing", "Incoming"]
        if kind == "pair":
            titles += ["State"]
        else:
            a = a[:, :2]
    else:
        raise ValueError("Unknown spatial layer.")
    if export:
        return xy, a, titles
    size = 1700 if kind == "mix" else 24500
    sel = np.arange(n)
    if d.get("box"):
        box = np.asarray(d["box"].split(","), float)
        if len(box) != 4 or not np.isfinite(box).all():
            raise ValueError("Invalid area coordinates.")
        x, y, b, c = box
        sel = np.flatnonzero((xy[:, 0] >= x) & (xy[:, 1] >= y) & (xy[:, 0] <= b) & (xy[:, 1] <= c))
    if not len(sel):
        raise ValueError("No positions selected.")
    ix = (
        sel
        if len(sel) <= size
        else np.sort(np.random.default_rng(31).choice(sel, size, replace=False))
    )
    scale = []
    pos = []
    for v in a.T:
        t = v[v > 0]
        scale.append(float(np.quantile(t, 0.98)) if len(t) else 1)
        pos.append(len(t))
    response = dict(
        id=k,
        xy=xy[ix].astype("d").round(4).tolist(),
        values=a[ix].astype("d").round(7).tolist(),
        labels=titles,
        scale=scale,
        positive=pos,
        total=n,
        selected=len(sel),
        shown=len(ix),
    )
    if kind == "pair":
        response.update(states=np.bincount(a[:, 2].astype(int), minlength=4).tolist())
    return response


def query(d):
    v = d.get("view", "info")
    if v == "coverage":
        return read(H / "coverage.json")
    p, s, m = get(d)
    if v in ("linked", "contrast"):
        return getattr(linked_service, v)(p, s, m, d)
    if v == "info":
        return m
    if v == "links":
        return dict(rows=links(p, m))
    if v == "role":
        return role(p, m, d)
    if v == "region":
        return region(p, m, d)
    if v == "map":
        return mapdata(p, s, m, d)
    raise ValueError("Unknown spatial analysis.")


def lines(it):
    f = io.StringIO()
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    for a in it:
        w.writerow(
            ["'" + t if isinstance(t, str) and t.startswith(("=", "+", "-", "@")) else t for t in a]
        )
        if f.tell() > 81920:
            yield f.getvalue().encode()
            f.seek(0)
            f.truncate()
    yield f.getvalue().encode()


def download(d):
    p, s, m = get(d)
    k = m["id"]
    view = d.get("view", "links")
    tag = view
    if view in ("linked", "contrast"):
        return (
            f"HiMOHub_{k}_{view}.tsv",
            "text/tab-separated-values",
            lines(getattr(linked_service, view)(p, s, m, d, True)),
        )
    if view == "cluster":
        return (
            f"HiMOHub_{k}_cluster_summary.npz",
            "application/octet-stream",
            old.chunks(p / "cluster.npz"),
        )
    if view == "components":
        return (
            f"HiMOHub_{k}_components.npz",
            "application/octet-stream",
            old.chunks(p / "linked.npz"),
        )
    if view in ("bundle", "pdf"):
        ext = "pdf" if view == "pdf" else "zip"
        path = p / ("section.pdf" if ext == "pdf" else "bundle.zip")
        if not path.exists():
            raise ValueError("This export is being prepared.")
        return f"HiMOHub_{k}_spatial.{ext}", "application/" + ext, old.chunks(path)
    if view == "links":
        rows = links(p, m)

        def data():
            yield rows[0].keys()
            for r in rows:
                yield r.values()
    elif view == "role":

        def data():
            with np.load(p / "roles.npz") as z:
                R = z["R"]
            yield ["family", "source", "target", "strength", "positive_pairs"]
            for a, r in enumerate(m["families"]):
                for i, j in np.ndindex(R.shape[1:3]):
                    yield [
                        r["name"],
                        m["names"][i],
                        m["names"][j],
                        R[a, i, j, 0],
                        int(R[a, i, j, 1]),
                    ]
    elif view == "sources":

        def data():
            with np.load(s / "network.npz") as z:
                t = z["vals"]
            lr = old.read(s / "lr.json")
            yield ["ligand", "receptor", "sender", "receiver", "strength"]
            for j, x in enumerate(t):
                for a, b in zip(*np.nonzero(x)):
                    yield [*lr[j][:2], m["names"][a], m["names"][b], float(x[a, b])]
    elif view == "region":

        def data():
            with np.load(p / "region.npz") as z:
                genes = np.load(s / "genes.npy")[z["gene"]].tolist()
                v = z["stats"]
            yield [
                "domain",
                "gene",
                "mean",
                "outside_mean",
                "positive_pct",
                "outside_positive_pct",
                "weighted_delta",
            ]
            for i, r in enumerate(m["domains"]):
                for gene, scores in zip(genes, v[i]):
                    yield [r["domain"], gene, *scores.tolist()]
    elif view == "map":
        xy, val, labels = mapdata(p, s, m, d, True)
        key = d.get("kind", "mix")
        tag = key + ("_" + str(int(d.get(key, "0"))) if key in ("family", "pair") else "")

        def data():
            yield ["position", "x", "y", *labels]
            for j, ((x, y), v) in enumerate(zip(xy, val)):
                yield [j, x, y, *v.tolist()]
    else:
        raise ValueError("Unknown spatial export.")
    return f"HiMOHub_{k}_{tag}.tsv", "text/tab-separated-values", lines(data())
