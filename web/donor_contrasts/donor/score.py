#!/usr/bin/env python3
"""Reanalyse frozen high-confidence donor pseudobulks without opening archived cells."""

from pathlib import Path
import os, json

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, pandas as pd
from scipy.stats import t, false_discovery_control

D = Path(__file__).resolve().parent


def path(directory, s):
    return D.parents[1] / directory / s


def read(f, **kwargs):
    return pd.read_table(f, keep_default_na=False, **kwargs)


def save(df, name):
    df.to_csv(D / name, index=False, sep="\t", float_format="%.9g", na_rep="NA")


def bh(p):
    a = np.asarray(p, float)
    m = np.isfinite(a)
    b = np.full(a.shape, np.nan)
    if m.sum():
        b[m] = false_discovery_control(a[m])
    return b


def metadata():
    r = np.load(path("reference_atlas", "release/analysis_rows.npy"), mmap_mode="r")
    assert len(r) == 23031807 and np.array_equal(
        r, np.load(path("program_discovery", "discovery/population/archive_row.npy"), mmap_mode="r")
    )
    u = read(path("study_models", "release/HiMOHub30_projects.tsv"))
    assert len(u) == 260 and u.profiles.sum() == len(r)
    c = read(path("study_models", "clinical/comparisons.tsv"))
    alias = {
        b: r.source
        for r in read(path("shared_response_figures", "origin/source_key.tsv")).itertuples()
        for b in r.blocks.split("|")
    }

    def src(b):
        return alias.get(b, b)

    u["source_id"] = u.source_group.map(src)
    c = c.merge(
        u[["id", "project", "source_group", "source_id", "diseases"]], validate="many_to_one"
    )
    c["discovery"] = c.source_id.isin(set(read(path("program_families", "atlas/membership.tsv")).block.map(src)))
    roster = read(path("response_endotypes", "modules28/public/Module28_roster.tsv"))
    c["previous_multicell"] = c.source_id.map(
        roster.assign(s=roster.block.map(src))
        .groupby("s")
        .fold.agg(lambda x: "|".join(sorted(set(x))))
    ).fillna("No")
    c["legacy_DE_source"] = c.source_id.isin(c.loc[c.added.eq(0), "source_id"])
    c["control_design"] = c.reference.str.lower().str.contains(
        "control|healthy|normal"
    ) & ~c.contrast.eq("x011_007_ARI")
    c["eligible_source"] = ~c.id.eq(249)
    c["compartment"] = np.where(
        c.tissue.str.lower().isin(["pbmc", "blood", "peripheral blood", "white blood cells"]),
        "Blood",
        "Tissue",
    )
    m = pd.concat(
        [
            read(path(directory, n))[
                [
                    "key",
                    "cluster",
                    "label",
                    "level",
                    "n_case",
                    "n_ref",
                    "profiles",
                    "n_donors",
                    "adjustment",
                ]
            ]
            for directory, n in [
                ("cellular_landscape", "differential/models.tsv"),
                ("clinical_groups", "newde/models.tsv"),
                ("study_models", "clinical/genes.tsv"),
            ]
        ]
    )
    m["contrast"] = m.key.str.rsplit("__", n=1).str[0]
    assert c.contrast.is_unique and m.key.is_unique and set(c.contrast) == set(m.contrast)
    assert (m.groupby("contrast").size() == c.set_index("contrast").sort_index().models).all()
    return c, m.merge(c[["contrast", "id", "paired"]], validate="many_to_one"), u


def location(row):
    cid = row.contrast
    for prefix, directory, folder in [
        ("x", "cellular_landscape", "differential"),
        ("new", "clinical_groups", "newde"),
        ("c46_", "study_models", "clinical"),
    ]:
        if cid.startswith(prefix):
            d = path(directory, folder + "/matrices") / cid
            return str(d / row.cluster), d / "genes.tsv"
    f = str(path("program_discovery", "discovery/models") / row.key)
    return f, f + ".gene"


def score():
    c, m, _ = metadata()
    save(c, "contrasts.tsv")
    panel = json.load(open(path("matrix_workspace", "refs/reference47.json")))["programs"]
    assert len(panel) == 85
    names = [i["name"] for i in panel] + ["IFN disjoint", "S100 disjoint"]
    assert len(set(names)) == 87
    sets = [set(i["genes"]) for i in panel]
    sets += [s - {"ANKRD22", "UTY"} for s in sets[:2]]
    assert not sets[-1] & sets[-2] and [len(x) for x in sets[-2:]] == [29, 28]
    save(
        pd.DataFrame({"program": names, "symbols": ["|".join(sorted(x)) for x in sets]}),
        "signatures.tsv",
    )
    out = []
    weight = []
    cache = {}
    ge = {}
    for j, r in enumerate(m.itertuples(index=False)):
        if j % 200 == 0:
            print(j, r.key, flush=True)
        f, genes = location(r)
        if genes not in ge:
            syms = tuple(read(genes).gene)
            if syms not in cache:
                pos = {x: i for i, x in enumerate(syms)}
                assert len(pos) == len(syms)
                subset = sorted(set(pos) & set.union(*sets))
                sel = np.array([pos[x] for x in subset])
                mat = np.array([[x in s for s in sets] for x in subset], float)
                n = mat.sum(0).astype(int)
                ok = n >= 0.8 * np.array(list(map(len, sets)))
                cache[syms] = (len(syms), sel, mat[:, ok] / n[ok], n[ok], np.array(names)[ok])
            ge[genes] = cache[syms]
        ng, sel, mat, n, labels = ge[genes]
        u = read(f + ".donors", dtype={"donor": str})
        a = read(f + ".design").iloc[:, 1].values
        assert np.isin(a, [1, 0]).all() and sum(a) == r.n_case and sum(1 - a) == r.n_ref, r.key
        assert u.donor.ne("").all() and u.donor.nunique() == r.n_donors, r.key
        if "group" in u:
            assert (u.group == a).all(), r.key
        counts = np.fromfile(f + ".bin", dtype="<i4").reshape((len(a), ng))
        depth = counts.sum(1)
        assert depth.min() > 0 and counts.min() >= 0, r.key
        if "dm" in u:
            assert np.array_equal(depth, u.dm), r.key
        s = np.log2(1 + counts[:, sel] * (1e6 / depth[:, None])) @ mat
        ds = (
            pd.DataFrame(s, columns=labels)
            .assign(donor=u.donor.values, group=a)
            .set_index(["donor", "group"])
        )
        assert ds.index.is_unique, r.key
        A, B = [ds.xs(i, level="group").sort_index() for i in (1, 0)]
        if r.paired:
            assert A.index.equals(B.index)
            d = (A - B).to_numpy()
            df = np.full(len(labels), len(d) - 1)
            e = d.mean(0)
            se = d.std(0, ddof=1) / np.sqrt(len(d))
        else:
            assert not len(A.index.intersection(B.index))
            A = A.to_numpy()
            B = B.to_numpy()
            x = A.var(0, ddof=1) / len(A)
            y = B.var(0, ddof=1) / len(B)
            e = A.mean(0) - B.mean(0)
            se = np.sqrt(x + y)
            with np.errstate(invalid="ignore"):
                df = (x + y) ** 2 / (x * x / (len(A) - 1) + y * y / (len(B) - 1))
        p = 2 * t.sf(abs(e) / np.where(se > 1e-12, se, np.nan), df)
        h = t.ppf(0.975, df) * se
        o = pd.DataFrame(
            {
                "key": r.key,
                "program": labels,
                "genes": n,
                "delta": e,
                "se": se,
                "lo": e - h,
                "hi": e + h,
                "p": p,
            }
        )
        o = o[o.program.isin(names[:85])].copy()
        o["q_model"] = bh(o.p)
        out.append(o)
        if r.cluster in [
            "MonoMac",
            "T",
            "Total",
            "B",
            "Epithelial",
            "Endothelial",
            "Fibroblast",
            "Plasma",
            "DC",
            "Neutrophil",
            "NK",
        ] and all(x in ds for x in names[-2:]):
            z = ds[names[-2:]].rename(columns=dict(zip(names[-2:], ["IFN", "S100"]))).reset_index()
            weight.append(z.assign(contrast=r.contrast, cluster=r.cluster))
    arr = pd.concat(out, ignore_index=True)
    arr["q_global"] = bh(arr.p)
    save(m, "models.tsv")
    save(arr, "programs.tsv.gz")
    pd.concat(weight, ignore_index=True).to_pickle(D / "private_scores.pkl")


if __name__ == "__main__":
    score()
