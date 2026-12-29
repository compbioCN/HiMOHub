from measure import *
from itertools import combinations


def cell_response():
    rows = []
    summ = []
    series = {}
    for code in ["282122", "278330"]:
        m, pr, pb, per, n, z = load(code)
        a = pair(m, code)
        t = pd.read_pickle(Q / (code + ".pkl"))
        if code == "282122":
            t = t[t.arm == "case"].copy()
        if code == "278330":
            u = pd.read_table(P / "units.tsv")
            u = u[u.project == "GEO/GSE278330"].copy()
            u["gsm"] = [
                json.loads((S / c).with_name("meta.json").read_text())["name"].split("_")[0]
                for c in u.matrix
            ]
            h = pd.read_pickle(V / "follow/private/meta.pkl")
            u = u.join(h[h.project == "GEO/GSE278330"].set_index("sample_id")[["title"]], on="gsm")
            u["donor"] = u.title.str.split("_").str[0]
            u["site"] = "Skin"
            u["treatment"] = np.where(u.title.str.contains("_postTx_"), "Post", "Pre")
            u["inflammation"] = np.where(u.title.str.contains("_NL_"), "N", "I")
            t = t.join(u[["donor", "site", "treatment", "inflammation"]], on="unit")
        t["state"] = t.inflammation.str[0]
        t = t.merge(
            m.reset_index()[["donor", "site", "treatment", "state", "key"]],
            on=["donor", "site", "treatment", "state"],
            validate="m:1",
        )
        assert t.cells.sum() == m.cells.sum()
        t = t[t.lineage == "T"].groupby(["key", "cluster"]).sum(numeric_only=True)
        keep = ["Residency", "T17", "Effector", "IFN"]
        g = sum([genesets[k] for k in keep], [])

        def shared(z, p):
            b = t.loc[z]
            v = t.loc[p]
            x = b.index.intersection(v.index)
            ratio = np.minimum(b.loc[x].cells, v.loc[x].cells)
            ratio = ratio[ratio >= 5]
            if ratio.sum() < 20:
                return [np.nan] * (2 * len(keep))
            w = ratio / ratio.sum()
            out = []
            for a0 in [b, v]:
                m1 = a0.loc[w.index]
                q = np.log2(1 + 1e6 * m1[g].div(m1.depth, axis=0).mul(w, axis=0).sum())
                out += [q[genesets[k]].mean() for k in keep]
            return out

        s = pd.DataFrame([shared(tup.key, tup.key_after) for tup in a.itertuples()])
        left = s.iloc[:, : len(keep)].copy()
        right = s.iloc[:, len(keep) :].copy()
        left.columns = right.columns = keep
        mu, mv = pull(pb[["T " + k for k in keep]], a)
        mu.columns = mv.columns = keep
        for lab, first, last in [("Observed", mu, mv), ("Subtype matched", left, right)]:
            r = a[["donor", "arm"]].join(last - first).dropna()
            series[code, lab] = r
            for arm, h in r.groupby("arm"):
                v = h.groupby("donor")[keep].mean()
                if len(v) < 6:
                    continue
                for gene in keep:
                    d = v[gene]
                    rows.append(
                        [
                            code,
                            arm,
                            lab,
                            gene,
                            len(h),
                            len(v),
                            int((d > 0).sum()),
                            *test(d),
                            st.binomtest(int((d > 0).sum()), len(d)).pvalue,
                        ]
                    )
                for k1, k2 in combinations(keep, 2):
                    d = v[k1] - v[k2]
                    summ.append(
                        [
                            code,
                            arm,
                            lab,
                            k1 + " vs " + k2,
                            len(h),
                            len(v),
                            int((d > 0).sum()),
                            *test(d),
                            st.binomtest(int((d > 0).sum()), len(d)).pvalue,
                        ]
                    )
    pd.to_pickle(series, Q / "paired_t.pkl")
    for k, z in [("Tstate", rows), ("Tgap", summ)]:
        s = pd.DataFrame(
            z,
            columns="study arm weighting signal segments people positive beta lo hi p sign_p".split(),
        )
        s = adjust(s, ["weighting"])
        s["sign_q"] = s.groupby("weighting").sign_p.transform(st.false_discovery_control)
        export(s, k)
        print(
            s[
                (s.arm.isin(["IN", "Skin"]))
                & (s.signal.str.startswith("Residency") | s.signal.eq("T17"))
            ]
            .round(4)
            .to_string(index=False)
        )


def residual():
    vals = pd.read_pickle(Q / "paired.pkl")["282122"]
    rows = []
    for key, names in [
        (
            "Fraction",
            ["T", "IgG plasma", "IgA plasma", "C1Q macrophages", "Inflammatory fibroblast"],
        ),
        ("Expression", ["Plasma IgG", "Fibroblast IFN", "MonoMac IFN", "T T17", "T Residency"]),
    ]:
        base, s0, s1, change = vals[key]
        for name in names:
            h = base.join(s1[name]).dropna()
            v = h.groupby(["donor", "arm"])[name].mean().unstack().dropna(subset=["IN", "NN"])
            if len(v) < 4:
                continue
            d = v.IN - v.NN
            rows.append([key, name, len(v), v.IN.mean(), v.NN.mean(), *test(d)])
    s = adjust(
        pd.DataFrame(
            rows,
            columns="measure signal people previously_involved always_clear beta lo hi p".split(),
        ),
        ["measure"],
    )
    export(s, "matched")
    print(s.round(4).to_string(index=False))


if __name__ == "__main__":
    cell_response()
    residual()
