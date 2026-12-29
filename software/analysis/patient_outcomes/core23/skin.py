from data import *
from itertools import product

bulk = pd.read_pickle(Q / "study.pkl")
targets = ["Residency", "T17", "Effector", "IFN", "CXCL", "Skin stress"]
cols = ["Residency", "T17", "Effector", "IFN"]


def cohorts():
    k = "248121"
    u = pd.read_table(B / "perstudy/units.tsv")
    u = u[u.project == "GEO/GSE" + k].copy()
    u["gsm"] = [
        json.loads((R / "reference_atlas" / c).with_name("meta.json").read_text())[
            "source_name"
        ].split("_")[0]
        for c in u.matrix
    ]
    u["title"] = md(k).title.loc[u.gsm].values
    t = pd.read_pickle(Q / "raw_skin.pkl").join(u[["title"]], on="unit", validate="m:1")
    assert t.title.nunique() == 11
    t = t[t.title.str.startswith("P")].copy()
    t["who"] = t.title.str[-1]
    t["stage"] = t.title.str[:2].map({"PP": "Recurrent", "PN": "Resolved"})
    assert t.groupby(["who", "stage"]).unit.nunique().eq(1).all()
    print(t.groupby(["stage", "lineage"]).cells.sum().unstack().to_string(), t.cells.sum())
    cnt = t.groupby(["who", "stage", "lineage"]).cells.sum().unstack().fillna(0)
    agg = t.groupby(["who", "stage", "lineage"]).sum(numeric_only=True)
    d = pd.DataFrame(index=cnt.index)
    for name, lin in [
        ("T cells", "T"),
        ("Epithelial fraction", "Epithelial"),
        ("Myeloid fraction", "MonoMac"),
    ]:
        d[name] = 100 * cnt[lin] / cnt.sum(axis=1)
    for lin, terms in [
        ("T", cols),
        ("Epithelial", ["Skin stress", "IFN", "T17"]),
        ("MonoMac", ["CXCL", "IFN", "C1Q"]),
    ]:
        v = agg.xs(lin, level="lineage")
        for k in terms:
            d[lin + " " + k] = np.log2(
                1 + v[genes[k]].div(v.depth.where(v.cells >= 20), axis=0) * 1e6
            ).mean(axis=1)
    d["T17 minus residency"] = d["T T17"] - d["T Residency"]
    print(cnt[["T", "Epithelial", "MonoMac"]].to_string())
    yield "248121", d, [("Recurrent", "Resolved")]
    for c in ["229605", "30768"]:
        x, v = bulk[c]
        if c == "30768":
            who = v.title.str.extract("Patient (P[1-4])")[0]
            stage = v.title.str.split("@").str[-1].replace({"Week 12": "W12", "FLARE": "Relapse"})
            compare = [("W12", "LS"), ("Relapse", "W12"), ("Relapse", "LS")]
        else:
            who = v.title.str.extract("534-([0-9]+)")[0]
            stage = (
                v.title.str.extract("RNA (H0|H16 IGG|H16 OKT) EPI (NL|RES)")
                .fillna("")
                .agg(" ".join, axis=1)
            )
            compare = [(k + " RES", k + " NL") for k in ["H0", "H16 IGG", "H16 OKT"]] + [
                ("OKT RES", "OKT NL")
            ]
        d = pd.DataFrame({k: x[x.columns.intersection(genes[k])].mean(1) for k in targets})
        d["T17 minus residency"] = d.T17 - d.Residency
        d.index = pd.MultiIndex.from_arrays([who, stage], names=["who", "stage"])
        d = d[who.notna().values].copy()
        assert d.index.is_unique
        if c == "229605":
            for n in ["RES", "NL"]:
                h = (
                    (d.xs("H16 OKT " + n, level=1) - d.xs("H16 IGG " + n, level=1))
                    .dropna()
                    .reset_index()
                    .assign(stage="OKT " + n)
                )
                d = pd.concat([d, h.set_index(["who", "stage"])])
            compare.extend([("H16 OKT RES", "H16 IGG RES"), ("H16 OKT NL", "H16 IGG NL")])
        yield c, d, compare


def run():
    data = {}
    rows = []
    for k, d, comparisons in cohorts():
        data[k] = d
        for lhs, rhs in comparisons:
            v = d.xs(lhs, level=1)
            w = d.xs(rhs, level=1)
            for q in d.columns:
                z = (v[q] - w[q]).dropna()
                if len(z) < 4 or z.std() < 1e-7:
                    continue
                vals = z.values
                # exhaustive two-sided paired sign-flip test
                null = np.array(list(product([-1.0, 1.0], repeat=len(vals)))) @ vals
                p = (abs(null) >= abs(vals.sum()) - 1.0e-9).mean()
                rows.append(
                    [
                        "GSE" + k,
                        lhs,
                        rhs,
                        q,
                        v.loc[z.index, q].mean(),
                        w.loc[z.index, q].mean(),
                        *test(z)[:-1],
                        p,
                    ]
                )
    pub = pd.DataFrame(
        rows, columns="study lhs rhs score lhs_mean rhs_mean pairs higher beta lo hi p".split()
    )
    export(pub, "skin", ["study"])
    print(
        pub[
            (pub.study == "GSE248121")
            | ((pub.study == "GSE30768") & (pub.lhs == "Relapse") & (pub.rhs == "W12"))
            | ((pub.study == "GSE229605") & ((pub.lhs == "OKT RES") | (pub.q < 0.05)))
        ]
        .round(3)
        .to_string(index=False)
    )
    pd.to_pickle(data, Q / "skin.pkl")


if __name__ == "__main__":
    run()
