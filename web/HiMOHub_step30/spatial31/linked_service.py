"""Linked position and expression viewer. Position selections are evaluated on full arrays."""

from pathlib import Path
import numpy as np, base64
import spatial_service30 as old


def arrays(p, s, m, d):
    if not (p / "linked.npz").exists():
        raise ValueError("Embedding unavailable for this section.")
    with np.load(p / "linked.npz") as z:
        pc = z["pc"]
        groups = z["cluster"]
        axis = z["axis"]
        hv = len(z["columns"])
    layers = ["display", "depth", "richness"]
    if (s / "fast.ok").exists():
        xy, depth, rich = [np.load(s / ("fast_" + q + ".npy"), mmap_mode="r") for q in layers]
    else:
        with np.load(s / "map.npz") as z:
            xy, depth, rich = [z[q] for q in layers]
    px = np.load(s / "image_xy.npy") if (s / "tissue.png").exists() else None
    dom = np.load(s / "domains.npy")
    lab = old.top_lineage(np.load(s / "weights.npy"))
    k = m["id"]
    n = m["n"]
    gene = d.get("gene", "").strip()
    if gene:
        j = old.lookup(k, gene)
        gene = str(old.features(k)[0][j])
        signal = np.log1p(old.val(s, n, j) * 1e4 / depth)
    else:
        signal = np.zeros(n)

    def select(spec):
        if not spec:
            return np.zeros(n, dtype=bool)
        typ, *a = spec.split(",")
        if typ in ("d", "c", "l") and len(a) == 1:
            arr = {"d": dom, "c": groups, "l": lab}[typ]
            index = int(a[0])
            if not 0 <= index <= int(arr.max()):
                raise ValueError("Choose a cluster or domain from this section.")
            return arr == index
        if typ in ("img", "map", "pc") and len(a) == 4:
            pos = {"img": px, "map": xy, "pc": pc}[typ]
            if pos is None:
                raise ValueError("No registered image is available.")
            x, y, u, v = map(float, a)
            if not np.all(np.isfinite([x, y, u, v])) or x >= u or y >= v:
                raise ValueError("Invalid bounding box.")
            return (pos[:, 0] >= x) & (pos[:, 1] >= y) & (pos[:, 0] <= u) & (pos[:, 1] <= v)
        raise ValueError("Invalid position selection.")

    a = select(d.get("a", ""))
    b = select(d.get("b", "")) if d.get("b", "") else (~a if a.any() else a.copy())
    overlap = a & b
    a[overlap] = False
    b[overlap] = False
    return xy, px, pc, axis, hv, depth, rich, dom, lab, groups, gene, signal, a, b, overlap


def linked(p, s, m, d, download=False):
    xy, px, pc, axis, hv, depth, rich, dom, lab, groups, gene, signal, a, b, overlap = arrays(
        p, s, m, d
    )
    n = m["n"]
    if download:

        def records():
            yield (
                ["position", "x", "y"]
                + (["image_x", "image_y"] if px is not None else [])
                + ["PC" + str(i + 1) for i in range(len(axis))]
                + ["expression_cluster", "domain", "reference", "counts", "features", "selection"]
                + ([gene + "_log1p_CP10K"] if gene else [])
            )
            for i in range(n):
                yield (
                    [i, *xy[i]]
                    + ([*px[i]] if px is not None else [])
                    + [
                        *pc[i],
                        int(groups[i]) + 1,
                        int(dom[i]) + 1,
                        m["names"][lab[i]] if lab[i] >= 0 else "",
                        depth[i],
                        rich[i],
                        "A" if a[i] else "B" if b[i] else "Overlap" if overlap[i] else "",
                    ]
                    + ([signal[i]] if gene else [])
                )

        return records()
    rng = np.random.default_rng(318)
    ix = np.arange(n) if n <= 30000 else np.sort(rng.choice(n, 30000, replace=False))
    if n > 30000 and d.get("a"):
        ext = []
        for mask in [a, b]:
            c = np.flatnonzero(mask)
            ext.append(c if len(c) <= 1000 else rng.choice(c, 1000, replace=False))
        ix = np.union1d(ix, np.concatenate(ext))
    rows = np.column_stack(
        (
            ix,
            xy[ix],
            pc[ix, :2],
            groups[ix],
            dom[ix],
            lab[ix],
            depth[ix],
            rich[ix],
            signal[ix],
            a[ix].astype(int) + 2 * b[ix] + 3 * overlap[ix],
        )
    )
    summary = []
    for sel in [a, b]:
        count = int(sel.sum())
        summary.append(
            dict(
                n=count,
                counts=float(np.median(depth[sel])) if count else None,
                features=float(np.median(rich[sel])) if count else None,
                mean=float(signal[sel].mean()) if count and gene else None,
                positive=float((signal[sel] > 0).mean() * 100) if count and gene else None,
                weights=np.bincount(lab[sel] + 1, minlength=len(m["names"]) + 1).tolist(),
            )
        )
    result = dict(
        points=rows.round(7).tolist(),
        clusters=np.bincount(groups).tolist(),
        variances=axis.tolist(),
        hv=hv,
        overlap=int(overlap.sum()),
        summary=summary,
        gene=gene,
        scale=1.0,
    )
    if gene and signal.any():
        result["scale"] = float(np.quantile(signal[signal > 0], 0.99))
    if px is not None:
        result["image"] = base64.b64encode((s / "tissue.png").read_bytes()).decode("ascii")
        result["pixels"] = px[ix].round(4).tolist()
    return result


def contrast(p, s, m, d, download=False):
    *_, depth, rich, dom, lab, groups, gene, signal, a, b, overlap = arrays(p, s, m, d)
    n1, n2 = int(a.sum()), int(b.sum())
    if min(n1, n2) < 5:
        raise ValueError("Each group needs five non-overlapping positions for a summary.")
    genes = np.load(s / "genes.npy")
    X, ix, ip = old.sparse(s)
    pr = np.flatnonzero(np.diff(ip))
    size = len(pr)
    result = np.zeros((len(genes), 4), "d")
    if (
        d.get("a", "").startswith("c,")
        and (not d.get("b") or d["b"].startswith("c,"))
        and (p / "cluster.npz").exists()
    ):
        with np.load(p / "cluster.npz") as z:
            summaries = z["stats"]
        one = summaries[int(d["a"].split(",")[-1])].astype("d")
        two = (
            summaries[int(d["b"].split(",")[-1])].astype("d")
            if d.get("b")
            else summaries.sum(0, dtype="d") - one
        )
        result[:, 0] = one[:, 0] / n1
        result[:, 1] = two[:, 0] / n2
        result[:, 2] = 100 * one[:, 1] / n1
        result[:, 3] = 100 * two[:, 1] / n2
    else:
        for j in range(0, size, 512):
            jj = pr[j : j + 512]
            lo, hi = ip[jj[0]], ip[jj[-1] + 1]
            ii = ix[lo:hi]
            value = np.log1p(X[lo:hi] * 1e4 / depth[ii])
            starts = ip[jj] - lo
            for h, mask, num in [(0, a, n1), (1, b, n2)]:
                keep = mask[ii]
                result[jj, h] = np.add.reduceat(value * keep, starts, dtype="d") / num
                result[jj, h + 2] = np.add.reduceat(keep, starts, dtype="d") * (100 / num)
    delta = result[:, 0] - result[:, 1]
    order = pr[np.argsort(-np.abs(delta[pr]), kind="stable")]
    if download:

        def it():
            yield [
                "gene",
                "mean_A",
                "mean_B",
                "positive_A_pct",
                "positive_B_pct",
                "A_minus_B",
                "n_A",
                "n_B",
            ]
            for j in order:
                yield [genes[j], *result[j], delta[j], n1, n2]

        return it()
    return dict(
        genes=genes[order].tolist(),
        stats=np.column_stack((result[order], delta[order])).round(7).tolist(),
        n1=n1,
        n2=n2,
    )
