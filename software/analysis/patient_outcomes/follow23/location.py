from model import *

allvis, u = pd.read_pickle(Q / "landmarks.pkl")
z = u["100833"].copy()
candidates = [
    "IgG vs IgA",
    "C1Q vs MNP",
    "Residency vs T17",
    "Inflammatory vs stromal",
    "IgG",
    "C1Q",
    "Residency",
    "Fibroblast inflammation",
    "Myeloid inflammation",
    "Epithelial injury",
    "IFN",
    "CXCL",
]


def part():
    rows = []
    for label, t in [("All", z), ("Known history", z[z.prior.notna()])]:
        cov = ["current", "ileum"] + (["prior"] if label == "Known history" else [])
        d = t[t.groupby("who").site.transform("size") >= 2].copy()
        tmean = d.groupby("who")[cov].transform("mean").add_prefix("Person ")
        d = d.join(tmean)
        for k in allterms:
            d["Person mean"] = d.groupby("who")[k].transform("mean")
            d["Local"] = d[k] - d["Person mean"]
            adj = cov + list(tmean) + ["ind", "maint"]
            for variable, key in [("Local", "Person mean"), ("Person mean", "Local")]:
                rows.append(
                    [
                        label,
                        k,
                        variable,
                        len(d),
                        d.who.nunique(),
                        *fit(d, "later_pp", variable, [key] + adj),
                    ]
                )
            d["both"] = d["Person mean"] + d["Local"]
            rows.append(
                [
                    label,
                    k,
                    "Local minus mean",
                    len(d),
                    d.who.nunique(),
                    *fit(d, "later_pp", "Local", ["both"] + adj),
                ]
            )
    s = export(
        pd.DataFrame(rows, columns="group marker effect sites people beta lo hi p".split()),
        "regions",
        ["group", "effect"],
    )
    print(s.query("group=='All' and (q<.18 or marker=='IgG')").round(4).to_string(index=False))


def blood():
    b = pd.read_pickle(Q / "blood.pkl")
    d = z.join(b.add_prefix("Blood "), on="who", how="inner", validate="m:1").copy()
    rows = []
    adj = ["ileum", "current", "ind", "maint"]
    for k in allterms:
        d["Tissue"] = d[k]
        d["Blood"] = d["Blood " + k]
        for v, o in [("Tissue", "Blood"), ("Blood", "Tissue")]:
            rows.append(
                [k, v, len(d), d.who.nunique(), d.later.sum(), *fit(d, "later_pp", v, [o] + adj)]
            )
        d["combined"] = d.Tissue + d.Blood
        rows.append(
            [
                k,
                "Tissue minus blood",
                len(d),
                d.who.nunique(),
                d.later.sum(),
                *fit(d, "later_pp", "Tissue", ["combined"] + adj),
            ]
        )
    s = export(
        pd.DataFrame(rows, columns="marker effect sites people later_events beta lo hi p".split()),
        "blood",
        ["effect"],
    )
    print(s.query("q<.2 or marker=='IgG'").round(4).to_string(index=False))


if __name__ == "__main__":
    part()
    blood()
