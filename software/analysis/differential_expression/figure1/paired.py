from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats as st

here = Path(__file__).resolve().parent
root = here.parents[1]


def analysis(split=False):
    D = root / "program_families/atlas/foundation"
    d = pd.read_table(D / "all_sample_strata.tsv.gz", keep_default_na=False).set_index("uid")
    k = pd.read_table(root / "reference_atlas/report/Atlas_subtypes_named_key.tsv").set_index(
        "cluster"
    )
    cells = pd.read_table(D / "composition_cluster.tsv.gz").set_index("uid")
    canon = pd.read_table(root / "multiomics/overview/tissue_key.tsv", keep_default_na=False)
    d["site"] = d.tissue.map(canon.set_index("tissue").site14.to_dict())
    assert len(d) == len(cells) == 23090 and cells.sum().sum() == 23031807 and d.site.notna().all()
    assert cells.sum(1).eq(d.n).all() and (cells.sum() == k["count"].reindex(cells.columns)).all()
    # The GEO series label for GSE194078 distinguishes 9 cases and 2 controls.
    # In GSE138266, only MS-tagged donors have resolvable IDs in the frozen release.
    import json

    units = pd.read_table(root / "reference_atlas/release/units.tsv")
    g = d[(d.project == "GEO/GSE138266") & (d.role == "donor_count")]
    assert g.donor.nunique() == 6
    for u in units[units.unit.isin(g.unit)].itertuples():
        assert (
            "_MS"
            in json.loads((root / "reference_atlas" / u.matrix).with_name("meta.json").read_text())[
                "name"
            ]
        )
    assert (
        d.loc[(d.project == "GEO/GSE194078") & (d.reference_class == "control"), "donor"].nunique()
        == 2
    )
    d = d.loc[~((d.project == "GEO/GSE194078") & (d.reference_class == "control"))]
    d = d.loc[
        (d.role == "donor_count") & (d.modality == "cell") & (d.site != "No site"),
        ["block", "project", "donor", "disease", "site"],
    ]
    t = cells.loc[d.index, k[k.lineage == "T"].index]
    u = t if split else t.T.groupby(k.name).sum().T
    v = u.join(d).groupby(["block", "project", "donor", "site"]).sum(numeric_only=True)
    v = v[v.sum(1) >= 40]
    a = v.xs("Blood", level="site")
    b = v.drop(index="Blood", level="site")
    pairs = b.join(a, rsuffix="__blood", how="inner")
    assert len(pairs) == len(pairs.reset_index().drop_duplicates(["block", "donor"]))
    names = u.columns.to_list()
    case = pairs[names]
    blood = pairs[[g + "__blood" for g in names]]
    blood.columns = names
    bp = 100 * blood.div(blood.sum(1), axis=0)
    cp = 100 * case.div(case.sum(1), axis=0)
    di = cp - bp
    print(
        "total",
        len(di),
        "cells",
        case.sum().sum(),
        blood.sum().sum(),
        "projects",
        di.index.get_level_values("block").nunique(),
    )
    return k, d, pairs, bp, cp, di


def exact_wilcoxon(h):
    # Remove zero differences; resolve midrank ties using integer double ranks.
    h = np.asarray(h)
    z = h[h != 0]
    r = np.rint(2 * st.rankdata(np.abs(z))).astype(int)
    u = int(r[z > 0].sum())
    p = np.ones(1)
    for i in r:
        p = (np.pad(p, (i, 0)) + np.pad(p, (0, i))) * 0.5
    return min(1.0, 2 * min(p[: u + 1].sum(), p[u:].sum()))


def run(split=False):
    k, d, pairs, bp, cp, di = analysis(split)
    sel = di.groupby("site").size().loc[lambda t: t >= 10].index
    assert set(sel) == {"CSF", "Ileum"}
    q = pairs.loc[di.index.get_level_values("site").isin(sel)]
    assert q.index.get_level_values("project").value_counts().to_dict() == {
        "GEO/GSE194078": 9,
        "GEO/GSE138266": 5,
        "CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9": 64,
    }
    assert set(
        d[d.donor.isin(q.xs("Ileum", level="site").index.get_level_values("donor"))].disease
    ) == {"Crohn disease"}
    rng = np.random.default_rng(121)
    results = []
    sources = []
    for v, field, keylist in [
        (results, "site", sel),
        (sources, "project", di.index.get_level_values("project").unique()),
    ]:
        for code in keylist:
            mask = di.index.get_level_values(field) == code
            n = int(sum(mask))
            samples = rng.integers(0, n, size=(10000, n))
            for col in di.columns:
                h = di.loc[mask, col].values
                l, u = np.quantile(np.mean(h[samples], axis=1), [0.025, 0.975])
                tp = 1.0
                ci = (h.mean(), h.mean())
                if n > 1 and np.var(h) > 0:
                    tt = st.ttest_1samp(h, 0)
                    tp = tt.pvalue
                    ci = tt.confidence_interval()
                v.append(
                    dict(
                        subtype=col,
                        site=di.index.get_level_values("site")[mask][0],
                        scope=code,
                        pairs=n,
                        blood_pct=bp.loc[mask, col].mean(),
                        local_pct=cp.loc[mask, col].mean(),
                        mean_pp=h.mean(),
                        median_pp=np.median(h),
                        boot_lo=l,
                        boot_hi=u,
                        lo=ci[0],
                        hi=ci[1],
                        higher=np.sum(h > 0),
                        lower=np.sum(h < 0),
                        p=tp,
                        signed_rank_p=exact_wilcoxon(h),
                    )
                )
    r = pd.DataFrame(results)
    r["q"] = st.false_discovery_control(r.p)
    r["signed_rank_q"] = st.false_discovery_control(r.signed_rank_p)
    by = r.groupby("subtype")
    r["figure"] = (by.q.transform("max") < 0.05) & (
        by.mean_pp.transform(lambda x: abs(x).max()) >= 3
    )
    if split:
        r.drop(columns="figure").to_csv(here / "Tcell_by_cluster.tsv", sep="\t", index=False)
        return
    r["figure"] &= ~r.subtype.str.startswith("LEF1+")
    r.to_csv(here / "Tcell_paired.tsv", sep="\t", index=False)
    pd.DataFrame(sources).to_csv(here / "Tcell_sources.tsv", sep="\t", index=False)
    print(r[r.figure][["site", "subtype", "mean_pp", "lo", "hi", "q"]].to_string(index=False))
    print("total cells", pairs.loc[di.index.get_level_values("site").isin(sel)].values.sum())


if __name__ == "__main__":
    run()
    run(True)
