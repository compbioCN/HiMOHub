"""Directional enrichment on the tested universe, donor models and source-group summaries."""

from pathlib import Path
from functools import lru_cache
import warnings, math, threading
import numpy as np
from scipy import stats, sparse
from differential import service as de
from perstudy import service as sc
import service42

ROOT = Path(__file__).resolve().parents[2] / "HiMOHub_step30"
SETS = {
    "bp": "extra30/sources/c5.go.bp.gmt",
    "cc": "extra30/sources/c5.go.cc.gmt",
    "mf": "extra30/sources/c5.go.mf.gmt",
    "hallmark": "extra30/sources/hall.gmt",
    "kegg": "extra30/sources/c2.cp.kegg_medicus.gmt",
    "reactome": "extra31/sources/c2.cp.reactome.gmt",
    "tf": "extra31/sources/ChEA_2022.gmt",
}


@lru_cache(maxsize=7)
def gene_sets(library):
    if library not in SETS:
        raise ValueError("Unknown gene set library.")
    with (ROOT / SETS[library]).open() as stream:
        result = []
        for line in stream:
            name, url, *gs = line.strip().split("\t")
            if library == "tf" and not name.endswith("Human"):
                continue
            result.append(
                (
                    name,
                    url if url.startswith("https://www.gsea-msigdb.org/") else "",
                    frozenset(g.upper() for g in gs),
                )
            )
    return result


def adjust(p):
    p = np.asarray(p, dtype="d")
    if not p.size:
        return p
    perm = np.argsort(p)
    out = np.empty(len(p))
    out[perm] = np.minimum(
        1, np.minimum.accumulate((p[perm] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    )
    return out


def _donor_sf256(k, N, sizes, selected):
    # Small or sparse families spend very little time evaluating the tails.
    if len(k) < 128 or np.count_nonzero(k >= 0) < 128:
        return stats.hypergeom.sf(k, N, sizes, selected)
    # N and the foreground size are fixed within this direction. Each set has
    # 5..500 members, strictly fewer than N. k is the overlap minus one.
    keys = k.astype(np.int64, copy=False) * (int(sizes.max()) + 1) + sizes
    _, first, back = np.unique(keys, return_index=True, return_inverse=True)
    p = stats.hypergeom.sf(k[first], N, sizes[first], selected)
    return p[back]  # Original term order and multiplicity before BH adjustment.


def ora(rows, library="bp", *, _donor256=False):
    if library not in SETS:
        raise ValueError("Unknown gene set library.")
    # One symbol per measured target. Exclude conflicting directions from both foregrounds.
    universe = set()
    up = set()
    down = set()
    for g, b, p, q in rows:
        if not g or None in (b, p, q) or not all(math.isfinite(x) for x in (b, p, q)):
            continue
        g = str(g).strip().upper()
        if g in ("", "NA", "NAN", "NONE", "-"):
            continue
        universe.add(g)
        if q < 0.05 and b:
            (up if b > 0 else down).add(g)
    conflicts = up & down
    up -= conflicts
    down -= conflicts
    N = len(universe)
    out = {
        "library": library,
        "background": N,
        "conflicts": len(conflicts),
        "up_n": len(up),
        "down_n": len(down),
        "up": [],
        "down": [],
        "tested": 0,
    }
    if not up and not down:
        return out
    eligible = []
    for name, url, s in gene_sets(library):
        genes = s & universe
        if 5 <= len(genes) <= min(N - 1, 500):
            eligible.append((name, url, genes))
    out["tested"] = len(eligible)
    for direction, fg in [("up", up), ("down", down)]:
        if not fg or not eligible:
            continue
        sizes = []
        counts = []
        targets = []
        for name, url, genes in eligible:
            hits = fg & genes
            sizes.append(len(genes))
            counts.append(len(hits))
            targets.append(hits)
        sf = _donor_sf256 if _donor256 else stats.hypergeom.sf
        p = sf(np.array(counts) - 1, N, np.array(sizes), len(fg))
        q = adjust(p)
        for j in np.argsort(p):
            if not counts[j]:
                break
            name, url, _ = eligible[j]
            out[direction].append(
                dict(
                    term=name,
                    url=url,
                    hits=counts[j],
                    size=sizes[j],
                    ratio=f"{counts[j]}/{len(fg)}",
                    fold=counts[j] * N / (len(fg) * sizes[j]),
                    p=float(p[j]),
                    q=float(q[j]),
                    genes=", ".join(sorted(targets[j])),
                )
            )
    return out


def selected(i, k, a, b, pop):
    f = service42.registry[i]["fields"]
    if k not in f or a == b or min(a, b) < 0 or max(a, b) >= len(f[k]["labels"]):
        raise ValueError("Select two distinct study groups.")
    with np.load(service42.OUT / f"{i}.npz") as z:
        g = z[k]
        donors = z["donor"] if "donor" in z else None
    with np.load(sc.path(i) / "layout.npz") as l:
        if pop:
            level, index = pop.split(":", 1)
            if level not in ("lineage", "subtype", "local") or not 0 <= int(index) < len(
                sc.info(i)["fields"][level]
            ):
                raise ValueError("Invalid population.")
            g[l[level] != int(index)] = 0
        same_site = all(
            np.unique(l[m][(g == a + 1) | (g == b + 1)]).size == 1 for m in ["tissue", "modality"]
        )
    flags = np.where(g == a + 1, 1, np.where(g == b + 1, 2, 0)).astype("i4")
    if min(np.bincount(flags, minlength=3)[1:]) == 0:
        raise ValueError("Select a population present in both groups.")
    mode = "descriptive"
    if donors is not None and same_site and f[k]["role"] == "clinical":
        # A donor contributing to two conditions is not two independent observations.
        n = [np.bincount(donors[flags == v], minlength=int(donors.max()) + 1) for v in (1, 2)]
        both = (n[0][1:] > 0) & (n[1][1:] > 0)
        arms = [np.flatnonzero(y[1:] >= 20) + 1 for y in n]
        if both.any():
            common = np.intersect1d(*arms)
            arms = [common, common]
        if min(map(len, arms)) >= 3 and sum(map(len, arms)) <= 1200:
            mode = "paired" if both.any() else "independent"
            group = np.zeros(len(g), "i4")
            for v, arm in enumerate(arms):
                dest = np.zeros(len(n[0]), "i4")
                dest[arm] = np.arange(1, len(arm) + 1) + (len(arms[0]) if v else 0)
                mask = flags == v + 1
                group[mask] = dest[donors[mask]]
            return group, len(arms[0]), mode
    return flags, 1, mode


def aggregates(i, flags):
    # Sparse normalized expression, genes x profiles. Zeros for measured genes only.
    n = int(flags.max())
    shape = (n, len(sc._GENES))
    sums = np.zeros(shape, "f8")
    observed = np.zeros(shape, "i4")
    pos = np.zeros(shape, "i4") if n == 2 else None
    for u, offset, count in sc._UNITS[i]:
        group = flags[offset : offset + count]
        idx = np.flatnonzero(group)
        if not len(idx):
            continue
        folder = sc.path(i) / str(u)
        ptr, row, value = [
            np.load(folder / (key + ".npy"), mmap_mode="r") for key in ("ptr", "row", "value")
        ]
        observed[:, sc._COVER[u].astype(bool)] += np.bincount(group, minlength=n + 1)[1:, None]
        membership = sparse.csr_matrix(
            (np.ones(len(idx), "f"), (idx, group[idx] - 1)), shape=(count, n)
        )
        for start in range(0, len(sc._GENES), 1024):
            end = min(start + 1024, len(sc._GENES))
            sl = slice(ptr[start], ptr[end])
            mat = sparse.csr_matrix(
                (value[sl], row[sl], ptr[start : end + 1] - ptr[start]), shape=(end - start, count)
            )
            sums[:, start:end] += (mat @ membership).toarray().T
            if pos is not None:
                mat.data = (mat.data > 0).astype("f")
                pos[:, start:end] += (mat @ membership).toarray().T.astype("i4")
    return sums, observed, pos


guard = threading.BoundedSemaphore(1)


@lru_cache(maxsize=5)
def dynamic(i, k, a, b, pop):
    flags, cut, mode = selected(i, k, a, b, pop)
    with guard:
        sums, observed, pos = aggregates(i, flags)
    donor = mode != "descriptive"
    ix = np.flatnonzero((observed > 0).all(axis=0))
    if not len(ix):
        raise ValueError("No shared measurements for this selection.")
    x = sums[:, ix] / observed[:, ix]
    A = x[:cut]
    B = x[cut:]
    ma = A.mean(axis=0)
    mb = B.mean(axis=0)
    delta = ma - mb
    response = dict(
        mode=mode,
        n1=len(A) if donor else int((flags == 1).sum()),
        n2=len(B) if donor else int((flags == 2).sum()),
        profiles=int((flags > 0).sum()),
    )
    if donor:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            test = (
                stats.ttest_rel(A, B)
                if mode == "paired"
                else stats.ttest_ind(A, B, equal_var=False)
            )
            ci = test.confidence_interval()
        ok = (
            np.isfinite(test.statistic)
            & np.isfinite(test.pvalue)
            & np.isfinite(ci.low)
            & np.isfinite(ci.high)
        )
        idx = np.flatnonzero(ok)
        if not len(idx):
            raise ValueError("No genes with testable donor variation.")
        idx = idx[np.argsort(test.pvalue[idx])]
        q = adjust(test.pvalue[idx])
        rows = [
            dict(
                gene=sc._GENES[ix[j]],
                effect=float(delta[j]),
                a=float(ma[j]),
                b=float(mb[j]),
                lo=float(ci.low[j]),
                hi=float(ci.high[j]),
                p=float(test.pvalue[j]),
                q=float(v),
            )
            for j, v in zip(idx, q)
        ]
    else:
        pct = 100.0 * pos[:, ix] / observed[:, ix]
        rows = [
            dict(
                gene=sc._GENES[ix[j]],
                effect=float(delta[j]),
                a=float(ma[j]),
                b=float(mb[j]),
                pct1=float(pct[0, j]),
                pct2=float(pct[1, j]),
                na=int(observed[0, ix[j]]),
                nb=int(observed[1, ix[j]]),
            )
            for j in np.argsort(-np.abs(delta))
        ]
    return response, rows


def query(d):
    i = int(d["id"])
    if not 0 <= i < len(service42.registry):
        raise ValueError("Unknown project.")
    lib = d.get("library", "bp")
    meta = {}
    view = d.get("view", "genes")
    if view not in ("genes", "enrichment"):
        raise ValueError("Unknown operation.")
    reverse = d.get("reverse", "0")
    if reverse not in ["0", "1"]:
        raise ValueError("Unknown direction.")
    flip = reverse == "1"
    if d.get("model"):
        c, m, f = de.getmodel(d, de.getdata()["projects"][str(i)])
        raw = de._gene_rows(f)
        rows = [
            dict(gene=g, effect=v, lo=l, hi=h, p=p, q=q, mean=mu, t=t)
            for g, v, l, h, p, q, mu, t in raw
        ]
        meta = dict(
            mode="model",
            n1=m["n_case"],
            n2=m["n_ref"],
            profiles=m["profiles"],
            case=c["case"],
            ref=c["ref"],
        )
    else:
        meta, rows = dynamic(i, d["by"], int(d["a"]), int(d["b"]), d.get("population", ""))
    if flip:
        meta = {**meta, "n1": meta["n2"], "n2": meta["n1"]}
        if "case" in meta:
            meta["case"], meta["ref"] = meta["ref"], meta["case"]
        rows = [r.copy() for r in rows]
        for r in rows:
            r["effect"] = -r["effect"]
            if "lo" in r:
                r["lo"], r["hi"] = -r["hi"], -r["lo"]
            if "t" in r:
                r["t"] = -r["t"]
            for x, y in [("a", "b"), ("pct1", "pct2"), ("na", "nb")]:
                if x in r:
                    r[x], r[y] = r[y], r[x]
    result = (
        None
        if meta["mode"] == "descriptive"
        else ora(
            ((r["gene"], r["effect"], r["p"], r["q"]) for r in rows),
            lib,
            _donor256=meta["mode"] == "model" and bool(d.get("model")),
        )
    )
    if view == "enrichment":
        return result
    return dict(**meta, rows=rows, ora=result)
