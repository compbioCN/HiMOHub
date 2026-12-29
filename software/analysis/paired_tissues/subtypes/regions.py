from project import *
from scipy.spatial import cKDTree

anchors = [
    "LST1 CSF1R TYROBP AIF1 FCER1G",
    "KRT8 KRT18 KRT19 EPCAM KRT14 KRT5",
    "DCN COL1A1 COL1A2 PDGFRA",
    "VWF PECAM1 CDH5 CLDN5",
    "TRAC CD3D CD3E CD2",
    "CD79A MS4A1 CD19 BANK1",
]
black = set(" ".join(anchors).split())
# Avoid any genes shared across marker lists.
from collections import Counter

freq = Counter(sum(mo.values(), []))
split = {k: [g for g in v if g not in black and freq[g] == 1] for k, v in mo.items()}
weights = read(P / "weights.tsv").set_index("feature").loc[list(mo), "loading"].values


def spatial():
    d = []
    plot = []
    save(
        [
            dict(program=k, half=j + 1, genes="|".join(v[j::2]))
            for k, v in split.items()
            for j in range(2)
        ],
        "spatial_genes",
    )
    for f in sorted((S / "intermediate").glob("*.npz")):
        a = dict(np.load(f))
        x = np.c_[a["col"], np.sqrt(3) * a["row"]] / 2
        src, group, study, donor, dx = [str(a[k]) for k in ["src", "group", "study", "donor", "dx"]]
        if group not in ["lesion", "disease", "reference"]:
            continue
        y = pd.DataFrame(
            np.log2(1 + a["counts"] * 1.0e4 / a["umi"][:, None]), columns=a["genes"]
        ).dropna(axis=1)
        X = np.c_[
            np.ones(len(y)),
            np.log(a["umi"]),
            np.log(a["det"]),
            score(y, {str(j): s.split() for j, s in enumerate(anchors)}).dropna(axis=1),
        ]
        B = []
        for j in [0, 1]:
            sets = {k: v[j::2] for k, v in split.items()}
            assert all(len(set(v) & set(y)) >= 0.6 * len(v) for v in sets.values())
            val = score(y, sets).values
            res = val - X @ np.linalg.pinv(X) @ val
            sd = np.std(res, axis=0, ddof=1)
            B.append(np.divide(res, sd, out=np.zeros_like(res), where=sd > 1.0e-7) @ weights)
        B = np.array(B).T
        h = cKDTree(x).query_pairs(4.01, output_type="ndarray")
        dist = np.linalg.norm(x[h[:, 0]] - x[h[:, 1]], axis=1)
        if (dist < 1.01).sum() < 20:
            continue
        for r in range(1, 5):
            t = h[(dist > r - 0.99) & (dist < r + 0.01)]
            i, j = t.T
            if len(i) < 20:
                continue
            rr = np.corrcoef(B[np.r_[i, j], 0], B[np.r_[j, i], 1])[0, 1]
            d.append(
                dict(
                    study=study,
                    dx=dx,
                    source=src,
                    group=group,
                    person=donor,
                    radius=r,
                    spots=len(x),
                    rho=rr,
                )
            )
        if src.startswith("Skin"):
            plot.append((src, group, donor, x, st.zscore(B.mean(1)), str(a["sec"])))
    z = pd.DataFrame(d)
    assert z.rho.notna().all()
    z.to_pickle("sections.pkl")
    pd.to_pickle(plot, "skins.pkl")
    cohort = z.groupby(["source", "group", "person", "radius"]).rho.mean().unstack().dropna()
    summary = []
    rows = []
    for (s, g), u in cohort.groupby(["source", "group"]):
        for i in range(1, 5):
            summary.append(
                dict(source=s, group=g, radius=i, n=len(u), estimate=u[i].mean(), se=st.sem(u[i]))
            )
    for case, u in [
        ("All affected", cohort[cohort.index.get_level_values("group") != "reference"])
    ] + list(cohort[cohort.index.get_level_values("group") != "reference"].groupby("source")):
        for name, val in [("Adjacent", u[1]), ("Distance", u[1] - u[4])]:
            t = st.ttest_1samp(val, 0)
            lo, hi = t.confidence_interval()
            rows.append(
                dict(
                    source=case,
                    contrast=name,
                    n=len(val),
                    mean=val.mean(),
                    lo=lo,
                    hi=hi,
                    p=t.pvalue,
                )
            )
    paired = cohort[cohort.index.get_level_values("source").str.startswith("Skin")].unstack("group")
    for k, v in [("Skin", paired)] + list(paired.groupby("source")):
        val = v[1, "lesion"] - v[1, "reference"]
        t = st.ttest_1samp(val, 0)
        lo, hi = t.confidence_interval()
        rows.append(
            dict(source=k, contrast="Lesion", n=len(v), mean=val.mean(), lo=lo, hi=hi, p=t.pvalue)
        )
    print(save(rows, "spatial", True).round(5).to_string(index=False))
    save(summary, "decay")
    print(z[z.radius == 1].groupby(["source", "group", "dx"]).spots.agg(["sum", "size"]))


if __name__ == "__main__":
    spatial()
