"""Reconstruct integer pseudobulk for predeclared cohorts from the same named rows."""

from recover import *
from assemble import arr, read_csr
from design import label, level, write, gene_labels
import scipy.sparse as sp
import scipy.stats as st
import pandas as pd
import itertools
from collections import defaultdict

reg = json.loads((index / "labels.json").read_text())
assert np.array_equal(named, arr("archive_row"))
vocab = json.loads((H / "program_discovery/discovery/population/categories.json").read_text())


def designs(i):
    # (field, one-based groups, paired, tissue index, stratum, title prefix)
    if i == 9:
        yield "r_subgroup", 4, 3, False, 0, None, ""
    if i in [30, 31, 32]:
        for t in [2, 3]:
            yield "r_visit", t, 1, True, 0, None, ""
    if i in [33, 34]:
        yield "disease", 1, 2, False, 0, None, ""
    if i == 50:
        for s in [0, 1]:
            yield "r_diagnosis", 3, 2, False, s, None, ""
    if i in [62, 80, 99, 118, 228, 234]:
        yield "r_diagnosis", 2, 1, False, 0, None, ""
    if i in [125, 129, 173]:
        for a, b in [(2, 1), (3, 1), (3, 2)]:
            yield "dx46" if i == 129 else "r_diagnosis", a, b, False, 0, None, ""
    if i in [72, 248]:
        yield "r_lesion", 1, 2, True, 0, ("r_visit", 1), "Baseline · "
        for t in [2] if i == 72 else [2, 3]:
            yield "r_visit", t, 1, True, 0, ("r_lesion", 1), "Lesional · "
    if i == 74:
        for t in [1, 2]:
            yield "r_visit", 2, 1, True, 0, ("r_treatment", t), ["PBO · ", "TOFA · "][t - 1]
    if i == 77:
        yield "visit46", 1, 2, True, 0, None, "Sepsis · "
    if i in [145, 179]:
        for t in [0, 1] if i == 179 else [0]:
            yield "dx46", 1, 2, False, t, None, ""
    if i in [232, 233]:
        yield "dx46", 2, 1, False, 0, None, ""
    if i == 236:
        yield "r_activity", 1, 2, True, 0, None, ""
    if i == 254:
        yield "r_visit", 2, 1, True, 0, ("r_therapy", 1), "Adalimumab · "


def members(i, spec):
    k, a, b, pair, site, extra, prefix = spec
    field = reg[i]["fields"][k]
    case, ref = [prefix + field["labels"][j - 1] for j in (a, b)]
    tissue = info(i)["fields"]["tissue"][site]["label"]
    if i == 129:
        tissue = "PBMC"
    tech = info(i)["fields"]["modality"]
    assert len(tech) == 1
    path = index / f"{i}.npz"
    with np.load(path if path.exists() else B / f"clinical/index/{i}.npz") as f:
        keep = (f["donor"] > 0) & (np.load(P / f"perstudy/data/{i}/layout.npz")["tissue"] == site)
        if extra:
            keep &= f[extra[0]] == extra[1]
        donor = f["donor"]
        group = f[k]
    arms = [set(donor[keep & (group == g)]) for g in (a, b)]
    if pair:
        keep &= np.isin(donor, list(set.intersection(*arms)))
    else:
        assert not set.intersection(*arms)
    g = np.where(keep & (group == a), 1, np.where(keep & (group == b), 0, -1))
    return g, donor, case, ref, tissue, tech[0]["label"]


def quantities(i):
    # Calculate counts per unique combination of donor, observed conditions and cluster.
    specs = list(designs(i))
    verify(i)
    vals = [members(i, x) for x in specs]
    dk = np.column_stack([vals[0][1], *[v[0] for v in vals]])
    rows = []
    mats = []
    covered = []
    for u in allunits[i]:
        assert u["scale"] == "counts"
        key = u["unit"]
        j = int(u["local"])
        n = int(u["keep"])
        sl = slice(int(u["a"]), int(u["b"]))
        idx = arr("source_index")[sl]
        tags = np.column_stack([dk[j : j + n], arr("cluster")[sl]])
        unique, inv, num = np.unique(tags, axis=0, return_inverse=True, return_counts=True)
        tabs = pd.DataFrame(unique, columns=["donor", *range(len(vals)), "cluster"])
        tabs["cluster"] = np.asarray(vocab["cluster"])[tabs.cluster]
        tabs["n"] = num
        # Most GEO libraries represent a single donor and condition. Reuse checked program discovery counts.
        ps = H / "program_discovery/discovery/pseudobulk"
        original = sp.load_npz(ps / (key + ".npz")).tocsr()
        mapping = np.load(A / "core/units" / key / "genes.npy")
        pos = np.flatnonzero(mapping >= 0)
        covered.append(set(mapping[pos]))
        if np.all(tags[:, :-1] == tags[0, :-1]):
            s = pd.read_table(ps / (key + ".tsv"), dtype={"cluster": str})
            target = pd.Index(tabs.cluster).get_indexer(s.cluster)
            assert target.min() >= 0 and np.array_equal(np.bincount(target, weights=s.n), num)
            op = sp.csr_matrix(
                (np.ones(len(s), "i8"), (target, np.arange(len(s)))), shape=(len(tabs), len(s))
            )
            z = op @ original
        else:
            raw = read_csr(A / u["matrix"])
            op = sp.csr_matrix((np.ones(n, "d"), (inv, idx)), shape=(len(tabs), raw.shape[0]))
            gm = sp.csr_matrix(
                (np.ones(len(pos)), (pos, mapping[pos])), shape=(len(mapping), len(gene_labels))
            )
            z = (op @ raw) @ gm
            assert (z.data == np.rint(z.data)).all() and np.array_equal(z.sum(0), original.sum(0))
            z = z.astype("i8")
        assert z.min() >= 0 and z.max() < 2**31 and z.sum() == original.sum()
        rows.append(tabs)
        mats.append(z)
    return (
        specs,
        vals,
        pd.concat(rows, ignore_index=True),
        sp.vstack(mats, format="csr"),
        np.array(sorted(set.intersection(*covered))),
    )


def paired_rows(t, pair):
    if pair:
        t = t[t.donor.isin(t.donor.value_counts().loc[lambda x: x.eq(2)].index)]
    return t.sort_values(["group", "donor"])


def abundance(z, meta, pair):
    p = z.pivot_table(index="sid", columns="cluster", values="n", fill_value=0).fillna(0)
    out = []
    for c in p:
        if c == "Total":
            continue
        den = c.split(".")[0] if "." in c else "Total"
        assert (p[c] <= p[den]).all()
        ix = paired_rows(meta.loc[p[den] >= 100], pair)
        x, y = [ix.index[ix.group == j] for j in (1, 0)]
        if min(len(x), len(y)) < (5 if pair else 3) or (p[c][ix.index] >= 5).sum() < 5:
            continue
        rate = p[c] / p[den] * 100
        a, b = rate[x].to_numpy(), rate[y].to_numpy()
        if (np.var(a - b) if pair else a.var() + b.var()) <= 0:
            continue
        t = st.ttest_rel(a, b) if pair else st.ttest_ind(a, b, equal_var=False)
        ci = t.confidence_interval()
        if not np.isfinite([t.pvalue, t.statistic, ci.low, ci.high]).all():
            continue
        out.append(
            dict(
                cluster=c,
                label=label(c),
                level=level(c),
                n_case=len(a),
                n_ref=len(b),
                case_mean=float(a.mean()),
                ref_mean=float(b.mean()),
                effect=float(a.mean() - b.mean()),
                lo=float(ci.low),
                hi=float(ci.high),
                p=float(t.pvalue),
                q=None,
                denominator=label(den),
                method="Paired t test" if pair else "Welch t test",
                small=min(len(a), len(b)) < 5,
            )
        )
    for r, q in zip(out, st.false_discovery_control([r["p"] for r in out])):
        r["q"] = float(q)
    return sorted(out, key=lambda x: x["p"])


def run():
    plans = defaultdict(list)
    models = []
    props = {}
    checks = []
    for i in [
        *range(33, 35),
        50,
        62,
        72,
        74,
        77,
        80,
        99,
        118,
        125,
        129,
        145,
        173,
        179,
        228,
        232,
        233,
        234,
        236,
        248,
        9,
        30,
        31,
        32,
        254,
    ]:
        specs, vals, x, M, cov = quantities(i)
        for j, (spec, (g, don, case, ref, site, mode)) in enumerate(zip(specs, vals)):
            pair = spec[3]
            cid = f"c46_{i}_{j}"
            d = x[x[j] >= 0].copy()
            d["group"] = d[j]
            d["sid"] = d.groupby(["group", "donor"]).ngroup()
            meta = d[["group", "donor", "sid"]].drop_duplicates().set_index("sid").sort_index()
            assert len(meta) == meta.index.nunique()
            assert d.n.sum() == (g >= 0).sum()
            terms = pd.DataFrame(
                {
                    "sid": np.tile(d.sid, 3),
                    "cluster": np.r_[
                        d.cluster.values,
                        d.cluster.str.split(".").str[0].values,
                        np.full(len(d), "Total"),
                    ],
                    "n": np.tile(d.n, 3),
                }
            )
            grp = terms.groupby(["sid", "cluster"])
            op = sp.csr_matrix(
                (np.ones(len(terms), "i8"), (grp.ngroup(), np.tile(d.index, 3))),
                shape=(grp.ngroups, len(x)),
            )
            y = (op @ M).tocsr()[:, cov]
            assert y.max() < 2**31
            z = grp.n.sum().reset_index().join(meta, on="sid")
            z["row"] = np.arange(len(z))
            z["depth"] = y.sum(1).A1
            part = D / "matrices" / cid
            part.mkdir(exist_ok=True, parents=True)
            write(pd.DataFrame({"gene": gene_labels[cov]}), part / "genes.tsv")
            old = len(models)
            for c, s in z.groupby("cluster", sort=True):
                b = paired_rows(s[(s.n >= 20) & (s.depth >= 10000)], pair)
                nc = int(b.group.sum())
                nr = len(b) - nc
                ok = min(nc, nr) >= (5 if pair else 3)
                checks.append(
                    dict(
                        contrast=cid,
                        cluster=c,
                        n_case=nc,
                        n_ref=nr,
                        paired=int(pair),
                        eligible=int(ok),
                        profiles=b.n.sum(),
                    )
                )
                if not ok:
                    continue
                models.append(
                    dict(
                        cid=cid,
                        key=cid + "__" + c,
                        cluster=c,
                        n_case=nc,
                        n_ref=nr,
                        paired=int(pair),
                        profiles=b.n.sum(),
                    )
                )
                write(b[["row", "group", "donor", "sid"]], part / (c + ".donors"))
                y[b.row].toarray().astype("<i4").tofile(part / (c + ".bin"))
            print(i, case, ref, site, len(models) - old, flush=True)
            if len(models) == old:
                continue
            props[cid] = abundance(z, meta, pair)
            nc = int(meta.group.sum())
            nr = len(meta) - nc
            plans[str(i)].append(
                dict(
                    id=i,
                    key=cid,
                    case=case,
                    ref=ref,
                    tissue=site,
                    mode=mode,
                    title=site
                    + " · "
                    + ("scRNA" if mode == "cell" else "snRNA")
                    + " · "
                    + case
                    + " vs "
                    + ref,
                    n_case=nc,
                    n_ref=nr,
                    n_donors=meta.donor.nunique(),
                    paired=pair,
                    profiles=int(d.n.sum()),
                    source=allunits[i][0]["block"],
                    tier="Exploratory",
                    evidence=reg[i]["fields"][spec[0]]["source"]
                    + " · "
                    + reg[i]["fields"]["donor"]["source"],
                    small=min(nc, nr) < 5,
                    models=[],
                    prop_n=len(props[cid]),
                    prop_hits=sum(r["q"] < 0.05 for r in props[cid]),
                )
            )
    save("extra_models.tsv", models)
    save("eligibility.tsv", checks)
    (D / "plans.json").write_text(
        json.dumps(dict(contrasts=plans, abundance=props), allow_nan=False)
    )


if __name__ == "__main__":
    run()
