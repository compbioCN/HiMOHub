"""Separate tissue immunoglobulin and non-immunoglobulin signals in IBDome primary and paired sites."""

from analyze import *
import sys

sys.path.insert(0, str(ten.parent))
import pf030 as pf

G = cat.loc["PF003", "genes"].split("|")
iga = ["IGHA1", "IGHA2"]
igg = ["IGHG1", "IGHG2", "IGHG3", "IGHG4"]
arms = {
    "IgG": igg,
    "IgA": iga,
    "Ig genes": [x for x in G if x.startswith("IG") or x in ["MZB1", "JCHAIN"]],
}
arms["Other genes"] = [g for g in G if g not in arms["Ig genes"]]


def load():
    out = D / "all_points.tsv"
    if not out.exists():
        with pf.closing(
            pf.sqlite3.connect(pf.source().as_uri() + "?mode=ro&immutable=1", uri=True)
        ) as db:
            ids, u = pf.cohort(db)
            mp = (
                read("ensembl", R / "reference_atlas/core")
                .drop_duplicates("gene", keep=False)
                .set_index("gene")
                .id
            )
            source_map = dict(db.execute("select ensg,hgnc_symbol from genes"))
            keep = {
                mp[g]: g
                for g in sorted(set(G + ["EPCAM", "PTPRC", "CD68"]))
                if g in mp.index and source_map.get(mp[g]) == g
            }
            assert len(keep) == len(G) + 3
            sql = (
                "select gene_id,tpm from data_rnaseq where sample_id=? and gene_id in ("
                + ",".join("?" * len(keep))
                + ")"
            )
            Y = pd.DataFrame(
                [{keep[k]: np.log2(1 + v) for k, v in db.execute(sql, [i, *keep])} for i in ids]
            )
        w = read("ibdome_scores", prev)
        assert np.allclose(w.PF003, Y[G].mean(1))
        x = pd.concat([w, u[["person", "day"]], Y], axis=1)
        save(x, "all_points")
    return read("all_points")


def add(x):
    for arm, genes in arms.items():
        x[arm] = x[genes].mean(1)
    x["IgG vs IgA"] = x["IgG"] - x["IgA"]
    x["Ig fraction"] = np.exp2(x["IgG vs IgA"]) / (1 + np.exp2(x["IgG vs IgA"]))
    return x


arms0 = list(arms) + ["IgG vs IgA", "PF003"]


def fitparts():
    w = add(load())
    a = w[w.index_visit].merge(index[["site_idx"] + protein], on="site_idx", validate="1:1")
    a["Berlin"] = a.center.eq("Berlin").astype(int)
    out = []
    pt = []
    for dx, s in a.groupby("dx"):
        U, var, *_ = pcs(s)
        kept = np.searchsorted(np.cumsum(var), 0.7) + 1
        K = np.c_[s[ip].values, U[:, :kept]]
        y = standard(s.pathology.values)
        for model, C in [("Serum", K), ("SerumCell", np.c_[K, s[extra].values])]:
            for g in arms0 + G:
                pred = standard(s[g].values)
                if np.std(pred) < 0.01:
                    continue
                out.append(
                    dict(
                        dx=dx,
                        model=model,
                        g=g,
                        family="Parts" if g in arms0 else "Gene",
                        **fit(pred, y, C),
                    )
                )
                if g in arms0:
                    x1 = sm.OLS(pred, sm.add_constant(C)).fit().resid
                    y1 = sm.OLS(y, sm.add_constant(C)).fit().resid
                    pt.extend([[dx, model, g, a1, b1] for a1, b1 in zip(x1, y1)])
            for a1, b1 in [
                ("Ig genes", "Other genes"),
                ("Other genes", "Ig genes"),
                ("IgG", "IgA"),
                ("IgA", "IgG"),
            ]:
                out.append(
                    dict(
                        dx=dx,
                        model=model + " mutually adjusted",
                        g=a1,
                        family="Joint",
                        **fit(standard(s[a1].values), y, np.c_[C, s[b1].values]),
                    )
                )
    s = pd.DataFrame(out)
    s["q"] = s.groupby(["family", "model"]).p.transform(st.false_discovery_control)
    save(s, "Parts")
    save(pd.DataFrame(pt, columns=["dx", "model", "g", "x", "y"]), "parts_residuals")
    print(
        s.query("family!='Gene'")[["dx", "model", "g", "beta", "q"]].round(4).to_string(index=False)
    )
    print(
        s.query('family=="Gene" and q<.05')[["dx", "model", "g", "beta", "q"]]
        .round(4)
        .to_string(index=False)
    )
    vals = []
    pts = []
    rng = np.random.default_rng(24040)
    for dx, u in read("pairs", ten).groupby("dx"):
        y = w.merge(u[["person", "day"]], on=["person", "day"])
        y = (
            y[y.region.isin(["ileum", "colorectum"])]
            .sort_values(["day", "resected", "tissue"])
            .drop_duplicates(["day", "region"])
        )
        A, B = [y[y.region.eq(q)].set_index("day").reindex(u.day) for q in ["colorectum", "ileum"]]
        assert np.allclose(A.pathology - B.pathology, u.pathology.values) and np.allclose(
            A.IPSS, B.IPSS
        )
        d1 = u.pathology.values
        L = standard(st.rankdata(d1))
        null = L[np.argsort(rng.random((100000, len(d1))), axis=1)]
        for g in arms0 + G:
            d2 = (A[g] - B[g]).values
            if np.ptp(d2) < 1e-9:
                continue
            S = standard(st.rankdata(d2))
            rho = L @ S / len(d1)
            p = (1 + sum(abs(null @ S / len(d1)) >= abs(rho) - 1e-10)) / (len(null) + 1)
            vals.append([dx, g, "Parts" if g in arms0 else "Gene", len(d1), rho, p])
            pts.extend([[dx, g, a1, b1] for a1, b1 in zip(d1, d2)])
    z = pd.DataFrame(vals, columns="dx g family n rho p".split())
    z["q"] = z.groupby("family").p.transform(st.false_discovery_control)
    save(z, "PairedParts")
    save(pd.DataFrame(pts, columns="dx g d_hist d_score".split()), "paired_part_points")
    print(z.query('q<.05 or family=="Parts"').round(4).to_string(index=False))


if __name__ == "__main__":
    fitparts()
