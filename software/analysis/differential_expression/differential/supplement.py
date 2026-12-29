"""Independent checks of donor labels in GEO titles. Keep outside the frozen reference atlas donor index."""

from design import *
import hashlib, re, gzip, subprocess


def augment():
    ids = [118, 173, 228]
    f = D / "supplement"
    f.mkdir(exist_ok=True)
    cases = {
        "GEO/GSE213849": (
            "Skin · sorted CD3+ T cells",
            "Healthy control",
            ["Atopic dermatitis", "Prurigo nodularis"],
        ),
        "GEO/GSE231794": ("PBMC", "healthy control", ["progressive non-segmental vitiligo"]),
        "GEO/GSE335977": ("Blood · sorted gamma-delta T cells", "healthy control", ["psoriasis"]),
    }
    gsm = {}
    for file in (A / "technical/evidence").glob("*.gz"):
        p, o = json.load(gzip.open(file))
        if p not in cases:
            continue
        for j, g in enumerate(o["Sample_geo_accession"][0]):
            title = o["Sample_title"][0][j]
            assert re.search(r"(?:control|patient) [1-9]\d*$", title, re.I)
            traits = dict(s[j].split(": ", 1) for s in o["Sample_characteristics_ch1"])
            grp = traits.get("diagnosis", traits.get("disease state", ""))
            assert grp in [cases[p][1], *cases[p][2]]
            gsm[g] = (
                p,
                grp,
                hashlib.sha256((p + " " + title).encode()).hexdigest()[:20],
                traits.get("batch", ""),
            )
    x = readall()
    x = x[x.id.isin(ids)].copy()
    assert (x.donor == "").all()
    labeled = []
    for unit, rows in x.groupby("unit"):
        title = json.load(open((A / units.at[unit, "matrix"]).parent / "meta.json"))["name"]
        g = re.match(r"GSM\d+", title)[0]
        p, arm, d, batch = gsm[g]
        assert rows.project.iloc[0] == p
        rows = rows.copy()
        rows["group_label"] = arm
        rows["donor"] = d
        rows["batch"] = batch
        rows["gsm"] = g
        labeled.append(rows)
    x = pd.concat(labeled)
    assert x.gsm.nunique() == len(gsm) == 30 and x.donor.nunique() == 30
    write(
        x.groupby(["id", "project", "gsm", "group_label", "batch"]).n.sum().reset_index(),
        f / "evidence.tsv",
    )
    cover = sp.load_npz(A / "release/measured_genes.npz").astype(np.int32)
    plans = []
    models = []
    prop = []
    ratio = []
    for i, p in x.groupby("id"):
        pr = p.project.iloc[0]
        tissue, ref, tests = cases[pr]
        for j, case in enumerate(tests):
            y = p[p.group_label.isin([case, ref])].copy()
            y["group"] = y.group_label.eq(case).astype(int)
            y["sid"] = y.groupby(["group", "donor"]).ngroup()
            cid = "geo%d_%d" % (i, j)
            a = y[["donor", "group", "sid", "batch"]].drop_duplicates()
            blocked = a.batch.nunique() > 1 and a.groupby("batch").group.nunique().max() == 1
            plans.append(
                dict(
                    id=i,
                    project=pr,
                    key=cid,
                    case=case,
                    ref=ref,
                    tissue=tissue,
                    n_case=a.group.sum(),
                    n_ref=len(a) - a.group.sum(),
                    status="Clinical arm confounded with batch"
                    if blocked
                    else "Additional donor contrast",
                )
            )
            if blocked:
                continue
            part = f / "matrices" / cid
            part.mkdir(parents=True, exist_ok=True)
            m, M, cols = join_matrix(y, cover)
            m = m.join(a.set_index("sid"), on="sid")
            write(m, part / "strata.tsv")
            write(pd.DataFrame({"gene": cols}), part / "genes.tsv")
            for c, b in m[(m.n >= 20) & (m.depth >= 10000)].groupby("cluster"):
                if min(b.group.sum(), len(b) - b.group.sum()) < 3:
                    continue
                models.append(
                    dict(
                        cid=cid,
                        key=cid + "__" + c,
                        cluster=c,
                        n_case=b.group.sum(),
                        n_ref=len(b) - b.group.sum(),
                        paired=0,
                        profiles=b.n.sum(),
                    )
                )
                write(b[["row", "group", "donor", "sid"]], part / (c + ".donors"))
                M[b.row].toarray().astype("<i4").tofile(part / (c + ".bin"))
            z = m.pivot(index="sid", columns="cluster", values="n").fillna(0)
            g = a.set_index("sid").group
            for c in z.columns:
                if c == "Total":
                    continue
                parent = "Total" if "." not in c else clust.at[c, "lineage"]
                keep = z[parent] >= 100
                if (z.loc[keep, c] >= 5).sum() < 5 or min(
                    g[keep].sum(), keep.sum() - g[keep].sum()
                ) < 3:
                    continue
                v = (z[c] / z[parent]) * 100
                u1 = v[keep & g.eq(1)]
                u2 = v[keep & g.eq(0)]
                r = stats.ttest_ind(u1, u2, equal_var=False)
                if not np.isfinite(r.pvalue):
                    continue
                prop.append(
                    dict(
                        cid=cid,
                        cluster=c,
                        level=level(c),
                        label=label(c),
                        n_case=len(u1),
                        n_ref=len(u2),
                        case_mean=u1.mean(),
                        ref_mean=u2.mean(),
                        effect=u1.mean() - u2.mean(),
                        lo=r.confidence_interval().low,
                        hi=r.confidence_interval().high,
                        p=r.pvalue,
                    )
                )
            if {"T.09", "T.13", "T"}.issubset(z):
                keep = z["T"] >= 100
                v = np.log2((z["T.09"] + 0.5) / (z["T.13"] + 0.5))
                u1 = v[keep & g.eq(1)]
                u2 = v[keep & g.eq(0)]
                if min(len(u1), len(u2)) < 3:
                    continue
                r = stats.ttest_ind(u1, u2, equal_var=False)
                ratio.append(
                    dict(
                        cid=cid,
                        case=case,
                        n_case=len(u1),
                        n_ref=len(u2),
                        Treg=z["T.09"].sum(),
                        MAIT=z["T.13"].sum(),
                        delta=u1.mean() - u2.mean(),
                        lo=r.confidence_interval().low,
                        hi=r.confidence_interval().high,
                        p=r.pvalue,
                    )
                )
    a = pd.DataFrame(prop)
    a["q"] = a.groupby("cid").p.transform(lambda v: stats.false_discovery_control(v.values))
    b = pd.DataFrame(ratio)
    b["q"] = stats.false_discovery_control(b.p.to_numpy())
    write(pd.DataFrame(models), f / "extra_models.tsv")
    write(pd.DataFrame(plans), f / "plans.tsv")
    write(a, f / "abundance.tsv")
    write(b, f / "balance.tsv")
    print(a.shape, b.to_string(index=False))
    subprocess.run(["Rscript", "../extra.R"], cwd=f, check=True)


if __name__ == "__main__":
    augment()
