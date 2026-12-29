from base import *
from scipy.sparse import load_npz
from scipy.stats import t as td, false_discovery_control, chi2
from collections import Counter, defaultdict
import numpy as np

pan = {r["program"]: r["symbols"].split() for r in rows("scripts/programs.tsv")}


def fits(U, b, adj):
    g = np.array([i["arm"] == "case" for i in b]).astype(float)
    if adj == "paired":
        i = {r["pair"]: k for k, r in enumerate(b) if r["arm"] == "case"}
        j = {r["pair"]: k for k, r in enumerate(b) if r["arm"] == "control"}
        assert set(i) == set(j)
        diff = U[list(i.values())] - U[[j[k] for k in i]]
        df = len(i) - 1
        return diff.mean(0), diff.std(axis=0, ddof=1) / np.sqrt(len(i)), df
    cols = [np.ones_like(g), g]
    if adj != "none":
        for name in adj.split("+"):
            a = np.array([x[name] for x in b])
            assert "" not in a
            if len(set(a)) < 2:
                continue
            if name == "age":
                cols.append(a.astype(float) - a.astype(float).mean())
            else:
                cols.extend((a == v).astype(float) for v in sorted(set(a))[1:])
    X = np.column_stack(cols)
    assert np.linalg.matrix_rank(X) == len(cols)
    inv = np.linalg.inv(X.T @ X) @ X.T
    w = inv[1]
    h = np.sum(inv.T * X, axis=1)
    df = len(g) - len(cols)
    if h.max() > 0.99999:
        return w @ U, np.zeros(U.shape[1]), df
    e = U - X @ (inv @ U)
    return w @ U, np.sqrt(np.sum((e * (w / (1 - h))[:, None]) ** 2, 0)), df


def calc(p, fine=False):
    dat = []
    skips = Counter()
    j = p.name
    s = next(rows(p / "summary.tsv"))
    tests = [
        x
        for x in rows(p / "main_tests.tsv")
        if x["status"] == "ok"
        and not x["lineage"].startswith(
            ("Other", "All_captured", "Immune_aggregate", "Myeloid_mixed")
        )
    ]
    if not tests:
        return dat, skips
    labels = list(rows(p / "pseudobulk.tsv"))
    qc = {r["donor"] for r in rows(p / "qc.tsv") if int(r["kept"]) >= 100}
    sym = [x["symbol"] for x in rows(p / "features.tsv.gz")]
    cs = Counter(sym)
    ix = {g: i for i, g in enumerate(sym) if cs[g] == 1 and g != ""}
    d = load_npz(p / "counts.npz")
    assert d.shape == (len(labels), len(sym))
    for r in tests:
        l = r["lineage"]
        adj = r["adjust"]
        ii = [
            i
            for i, a in enumerate(labels)
            if a["donor"] in qc
            and a["lineage"] == l
            and int(a["cells"]) >= 20
            and int(a["umi"]) >= 10000
        ]
        if adj == "paired":
            both = set.intersection(
                *[
                    {labels[i]["pair"] for i in ii if labels[i]["arm"] == g}
                    for g in ["case", "control"]
                ]
            )
            ii = [i for i in ii if labels[i]["pair"] in both]
        b = [labels[i] for i in ii]
        n1, n0 = int(r["n1"]), int(r["n0"])
        assert len(b) == n1 + n0 and sum(t["arm"] == "case" for t in b) == n1, (
            p,
            l,
            len(b),
            n1,
            n0,
        )
        den = np.array([int(a["umi"]) for a in b])
        assert np.all(d[ii, :].sum(axis=1).A1 == den)
        for k, m in pan.items():
            g = [a for a in m if a in ix]
            y = d[ii, :][:, [ix[a] for a in g]].toarray().astype(float)
            ok = (y > 0).sum(0) >= max(3, len(ii) * 0.2)
            if sum(ok) < len(m) * 0.7:
                skips["low_coverage"] += 1
                continue
            u = np.log2(1 + 1e6 * y[:, ok] / den[:, None])
            ef, se, df = fits(np.column_stack([u.mean(1), u]), b, adj)
            if df < 3 or se[0] < 1e-9:
                skips["leverage_or_variance"] += 1
                continue
            diff = ef[0]
            delta = td.ppf(0.975, df) * se[0]
            pv = td.sf(abs(diff / se[0]), df) * 2
            loo = (diff * ok.sum() - ef[1:]) / (ok.sum() - 1)
            dat.append(
                dict(
                    contrast=j,
                    disease_id=s["disease_id"],
                    tissue=s["tissue"],
                    project=s["source"],
                    level="subtype" if fine else "broad",
                    lineage=l.split("|")[0],
                    subtype=l.partition("|")[2],
                    program=k,
                    n1=n1,
                    n0=n0,
                    n_genes=sum(ok),
                    genes="|".join(np.array(g)[ok]),
                    effect=diff,
                    se=se[0],
                    lo=diff - delta,
                    hi=diff + delta,
                    p=pv,
                    adjust=adj,
                    loo_sign=int((loo * diff > 0).all()),
                )
            )
    return dat, skips


def go():
    a = []
    c = Counter()
    done = []
    for path in [
        A / "analysis",
        B / "analysis",
        Path("fine/analysis"),
        Path("geo/analysis"),
        Path("extra/analysis"),
    ]:
        if not path.exists():
            continue
        for p in sorted(path.iterdir()):
            if not p.is_dir() or not (p / "main_tests.tsv").is_file():
                continue
            z, v = calc(p, "fine" in path.parts)
            a.extend(z)
            c.update(v)
            done.append(p.name)
    for r, q in zip(a, false_discovery_control([r["p"] for r in a])):
        r.update(bh=q)
    a.sort(key=lambda r: r["p"])
    write("analysis/programs.tsv", a)
    print("included", len(done), len(a), sum(x["bh"] < 0.05 for x in a), c, flush=True)
    # cross-system screen on previously selected contrasts only
    rep = {(x["contrast"], x["lineage"]) for x in rows(B / "analysis/representatives.tsv")}
    groups = defaultdict(list)
    for x in a:
        if x["level"] == "broad" and (x["contrast"], x["lineage"]) in rep:
            groups[x["program"], x["lineage"]].append(x)
    ans = []
    for (k, l), rs in groups.items():
        if len(rs) < 2:
            continue
        assert len(set(x["disease_id"][:2] for x in rs)) == len(rs)
        y = np.array([x["effect"] for x in rs])
        v = np.array([x["se"] ** 2 for x in rs])
        mean = np.average(y, weights=1 / v)
        Q = sum((mean - y) ** 2 / v)
        direct = []
        for sign in (1, -1):
            ps = sorted(x["p"] / 2 if sign * x["effect"] > 0 else 1 - x["p"] / 2 for x in rs)
            direct.append((ps[1] * (len(rs) - 1), sign))
        pv, sg = min(direct)
        same = len(set(x["genes"] for x in rs)) == 1
        ans.append(
            dict(
                program=k,
                lineage=l,
                systems=len(rs),
                direction=sg,
                aligned=sum(y * sg > 0),
                p=min(1, 2 * pv),
                fixed_members=int(same),
                heterogeneity_p=chi2.sf(Q, len(rs) - 1) if same else "",
                contrasts="|".join(x["contrast"] for x in rs),
            )
        )
    for col in ["p", "heterogeneity_p"]:
        vals = [x for x in ans if x[col] != ""]
        for x, q in zip(vals, false_discovery_control([x[col] for x in vals])):
            x[col + "_bh"] = q
        for x in ans:
            x.setdefault(col + "_bh", "")
    write("analysis/recurrent_programs.tsv", sorted(ans, key=lambda x: x["p"]))


if __name__ == "__main__":
    go()
