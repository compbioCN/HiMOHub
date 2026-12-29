"""Compare within-lineage and all-profile fractions in the identical donor set."""

from design import *


def main():
    v = pd.read_table("abundance.tsv")
    defs = pd.concat([pd.read_table(p, dtype={"code": str}) for p in ["primary.tsv", "new.tsv"]])
    assert defs.key.is_unique
    eligible = defs[defs.ref.isin(["Study controls", "Control white matter"])]
    old = pd.read_table(G / "abundance.tsv", dtype={"dx": str})
    old = old[old.denominator.eq("allprop")].copy()
    old["cid"] = old.p + "__" + old.dx
    out = []
    for y in eligible.itertuples():
        if y.is_discovery:
            a = old[old.cid.eq(y.key)].set_index("cluster")
        else:
            q = pd.read_pickle(D / "specs" / (y.key + ".pkl"))
            g = q.groupby("sid").group.first()
            c = q.groupby(["sid", "cluster"]).n.sum().unstack(fill_value=0)
            lt = q.groupby(["sid", "lineage"]).n.sum().unstack(fill_value=0)
            frac = 100 * c.div(c.sum(1), axis=0)
        for x in v[v.cid.eq(y.key)].itertuples():
            k = x.cluster
            if "." not in k:
                continue
            record = dict(
                cid=x.cid,
                project=I[I.id.eq(y.id)].index[0],
                id=y.id,
                case=y.case,
                tissue=y.tissue,
                mode=y.mode,
                source=y.block,
                is_discovery=y.is_discovery,
                cluster=k,
                label=label(k),
                n_case=x.n_case,
                n_ref=x.n_ref,
                minimum=min(x.n_case, x.n_ref),
                n=x.n_case + x.n_ref,
                relative=x.effect,
                relative_p=x.p,
                relative_q=x.q,
            )
            if y.is_discovery:
                w = a.loc[k]
                assert w["case"] == x.n_case and w.n == x.n_case + x.n_ref
                total = w.beta
                p = w.pval
            else:
                lin = clust.at[k, "lineage"]
                sel = lt[lin] >= 100
                z = frac[k]
                w0 = z[sel & g.eq(0)]
                w1 = z[sel & g.eq(1)]
                assert len(w0) == x.n_ref and len(w1) == x.n_case
                total = w1.mean() - w0.mean()
                p = stats.ttest_ind(w1, w0, equal_var=False).pvalue
            out.append(record | dict(total=total, total_p=p))
    t = pd.DataFrame(out).sort_values(["minimum", "n", "cid"], ascending=[False, False, True])
    # Pick a single eligible contrast per conservatively linked study source, irrespective of direction or P.
    out = []
    for name, table in [("at_least_5", t[t.minimum.ge(5)]), ("all", t), ("is_discovery", t[t.is_discovery])]:
        table = table.drop_duplicates(["source", "cluster"])
        write(table, D / f"recurrence_{name}.tsv")
        results = []
        for (k), b in table.groupby("cluster"):
            if len(b) < 6:
                continue
            for field in ["relative", "total"]:
                u = b[b[field].abs().gt(1e-12)]
                if len(u) < 6:
                    continue
                positive = u[field].gt(0).sum()
                p = stats.binomtest(positive, len(u), 0.5, alternative="two-sided").pvalue
                results.append(
                    dict(
                        cluster=k,
                        label=label(k),
                        scope=name,
                        denominator="parent" if field == "relative" else "all named",
                        sources=len(u),
                        diagnosis_labels=u.case.nunique(),
                        tissues=u.tissue.nunique(),
                        pos=positive,
                        neg=len(u) - positive,
                        effect=u[field].median(),
                        p=p,
                    )
                )
        a = pd.DataFrame(results)
        a["q"] = stats.false_discovery_control(a.p)
        print(name, len(a), a.sort_values("q").head(5).to_string(index=False))
        out.append(a)
    write(pd.concat(out), D / "recurrence.tsv")
    write(t, D / "matched_denominators.tsv")


if __name__ == "__main__":
    main()
