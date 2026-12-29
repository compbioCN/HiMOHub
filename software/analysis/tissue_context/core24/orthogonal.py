"""Compare vessel signals with endothelial reference genes and endoscopy in a separate resection cohort."""

from course import *

terms = [
    "Junctions",
    "Adhesion",
    "CXCL9/10",
    "Endothelium",
    "Vascular vs adhesion",
    "Vascular vs CXCL",
]


def additional(t):
    for k in terms[:3]:
        t[k + " vs EC"] = t[k] - t.Endothelium
    return t


def biology():
    a = pd.read_pickle(Q / "bulk.pkl")
    out = []
    genes = []
    for file in ["serial", "other"]:
        expr, meta = pd.read_pickle(Q / (file + ".pkl"))
        for k, v in meta.items():
            if (k, "Active") not in a:
                continue
            v = v.copy()
            if file == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            y = expr[k].loc[v.index]
            w = visits.get(k, 16 if dx(k) == "AD" else 12)
            use = panels["Junctions"] + panels["Adhesion"] + panels["CXCL9/10"]
            x = y[use]
            d = x[v.visit == 0]
            x = (x - d.mean()) / d.std(ddof=0)
            r, s = pair(k, v.join(x), w)
            u = (s[use] - r[use]).groupby("who").mean()
            b = additional(a[k, "Active"])
            assert u.index.equals(b.index)
            for g in use:
                genes.append(["GSE" + k, scope(k), g, *test(u[g])])
            for term in b:
                if term.endswith(" vs EC"):
                    out.append(["GSE" + k, scope(k), term, *test(b[term])])
    frames = []
    for j, rows in [("gene", genes), ("reference", out)]:
        z = save(
            pd.DataFrame(rows, columns="study organ term people positive beta lo hi p".split()), j
        )
        for term, t in z.groupby("term"):
            for organ, v in [("All", t), *t.groupby("organ")]:
                frames.append([j, organ, term, v.people.sum(), *test(v.beta)])
    g = save(
        pd.DataFrame(
            frames, columns="type organ term people studies positive beta lo hi p".split()
        ),
        "markers",
        ["type"],
    )
    print(g[g.organ == "All"].round(4).to_string(index=False))


def trial():
    m, y = pd.read_pickle(W / "clinical24/private/data.pkl")
    a = m[m.location.ne("Ctrl")].copy()
    a["who"] = a.title.str.extract(r"P_(\d+)_")[0]
    a["female"] = a.gender.eq("Female") * 1.0
    a["smoking"] = a.smoking.eq("Yes") * 1.0
    a["anti"] = a["postoperative anti tnf treatment"].eq("Yes") * 1.0
    a["any"] = a.rutgeertrec.eq("Rec") * 1.0
    a["moderate"] = a.rutgeerts.isin(["i2a", "i2b", "i3", "i4"]) * 1.0
    a["ileal"] = a.rutgeerts.isin(["i2b", "i3", "i4"]) * 1.0
    b, gl = score(y.loc[a.index], a.location.eq("M0I"))
    print({k: gl[k] for k in terms[:4]})
    b = additional(b[terms].copy())
    df = a.join(b).set_index(["who", "location"])
    assert df.index.is_unique
    r = df.xs("M0I", level=1)
    s = df.xs("M6", level=1)
    common = r.index.intersection(s.index)
    assert len(common) == 116
    r, s = r.loc[common], s.loc[common]
    rows = []
    paired = []
    for name in b:
        for ep in ["any", "moderate", "ileal"]:
            X = sm.add_constant(s[["female", "smoking", "anti", ep]].assign(start=r[name]))
            t = sm.OLS(s[name], X).fit(cov_type="HC3", use_t=True)
            rows.append(
                [
                    name,
                    ep,
                    len(common),
                    s[ep].sum(),
                    t.params[ep],
                    *t.conf_int().loc[ep],
                    t.pvalues[ep],
                ]
            )
        for label, select in [("i0", s["any"] == 0), ("i1 or higher", s["any"] == 1)]:
            paired.append([name, label, *test((s[name] - r[name])[select])])
    z = save(
        pd.DataFrame(rows, columns="term endpoint people affected beta lo hi p".split()),
        "resection",
    )
    save(
        pd.DataFrame(paired, columns="term endpoint people positive beta lo hi p".split()),
        "res_changes",
    )
    print(
        z[z.endpoint.eq("any") | z.term.eq("Vascular vs adhesion")].round(4).to_string(index=False)
    )


if __name__ == "__main__":
    biology()
    trial()
