from scores import *
from interactions import summarize
from collections import namedtuple
from functools import reduce


def corrected_study(gs):
    rows = []
    shift = []
    collection = []
    for g in s[s.project == gs].itertuples():
        i, z, Y, g = load(g)
        if gs == "GSE110607":
            keep = z.pair.ne("14")
            Y = Y.loc[:, keep.values]
            z = z.loc[keep].copy()
            g = g._replace(df="11")
            i.update(n_case=12, n_ref=12)
            z.index = z.title.str.split("_").str[0]
            Y.columns = z.index
            collection.append((i, z, Y, g))
        elif gs in ["GSE32146", "GSE42921"] and g.contrast.endswith("_UC"):
            keep = ~z["sample"].isin(["GSM1291186", "GSM1291195"])
            assert (~keep).sum() == 1
            Y = Y.loc[:, keep.values]
            z = z.loc[keep].copy()
            g = g._replace(df=str(int(g.df) - 1))
            i.update(n_case=int(g.n1) - 1)
        elif gs == "GSE104471":
            i.update(adjust="sex+age+chip+row+column")
        y, raw, p, gv = project(Y)
        r = stats(i, design(z, g, extra=True), y, raw, p)
        rows.append(r)
        shift.append(summarize(i, z, Y, g))
    if gs == "GSE110607":
        i, z, _, g = collection[0]
        probe = sorted(reduce(set.intersection, [set(obj[2].index) for obj in collection]))
        assert all(
            z[["arm", "sex", "pair"]].equals(q.loc[z.index, ["arm", "sex", "pair"]])
            for _, q, _, _ in collection
        )
        y, raw, p, gv = project(
            sum(Y.loc[probe, z.index] for _, _, Y, _ in collection) / len(collection)
        )
        a = stats(dict(gse=gs, n_pairs=12, scale="beta", n_lineages=4), design(z, g), y, raw, p)
        ydif = []
        for i1 in range(2):
            keep = [u for u in p.genes.iloc[i1].split("|") if u != "ANKRD22"]
            ydif.append(gv[keep].mean(axis=1).values)
        D = ydif[0] - ydif[1]
        b, se, l, h, pv, df = fit(design(z, g), D[:, None])
        a = pd.concat(
            [
                a,
                pd.DataFrame(
                    [
                        dict(
                            program="IFN minus S100, disjoint genes",
                            gse=gs,
                            n_pairs=12,
                            scale="beta",
                            n_lineages=4,
                            eligible=True,
                            effect=b[0],
                            se=se[0],
                            ci_low=l[0],
                            ci_high=h[0],
                            p=pv[0],
                            df=df,
                        )
                    ]
                ),
            ],
            ignore_index=True,
        )
        write(corrected(a), "cotwin_mean")
    return pd.concat(rows), pd.DataFrame(shift)


if __name__ == "__main__":
    x = pd.read_table("programs.tsv")
    v = pd.read_table("ifn_vs_s100.tsv")
    studies = ["GSE110607", "GSE104471", "GSE32146", "GSE42921"]
    rows = [corrected_study(study) for study in studies]
    for k, (df, name) in enumerate([(x, "final_programs"), (v, "final_ifn_vs_s100")]):
        allrows = pd.concat(
            [df[~df.gse.isin(studies)], *[row[k] for row in rows]], ignore_index=True
        )
        allrows = allrows.drop(
            columns=["chip_row_col_effect", "chip_row_col_p", "q"], errors="ignore"
        )
        allrows.loc[allrows.gse.isin(studies), "max_effect_error"] = np.nan
        allrows = corrected(allrows)
        write(allrows, name)
        print(name, len(allrows), allrows.eligible.sum(), allrows.q.lt(0.05).sum())
