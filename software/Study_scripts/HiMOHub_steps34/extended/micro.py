from submit import *


def centered(X):
    z = np.log2(X + 0.5)
    return z - z.mean(1, keepdims=True)


def gsa():
    with gzip.open("tables/gsa_genus.tsv.gz", "rt") as f:
        g = csv.reader(f, delimiter="\t")
        key = next(g)[1:]
        rows = list(g)
        features = np.array([r[0] for r in rows])
        X = np.array([r[1:] for r in rows], int).T
    meta = read("tables/gsa_samples.tsv")
    assert key == [r["sample"] for r in meta] and np.array_equal(
        X.sum(1), [int(r["assigned"]) for r in meta]
    )
    assert min(int(r["assigned"]) for r in meta) > 0
    rows = [
        dict(
            sample=r["sample"],
            donor=r["sample"],
            arm="case" if r["group"] == "2" else "control",
            region=r["region"],
            month="m" + r["month"],
            file_id=one("19bd90")["file_id"],
        )
        for r in meta
    ]
    for suffix, select, adj in [
        ("shared", [i for i, r in enumerate(rows) if r["region"] != "Hubei"], "region+month"),
        ("Beijing", [i for i, r in enumerate(rows) if r["region"] == "Beijing"], "month"),
    ]:
        y = X[select]
        keep = (y > 0).mean(0) >= 0.1
        submit(
            "RA_16S_" + suffix,
            "GSA/CRA003232",
            "16S",
            "01.01",
            "stool",
            "RA vs healthy",
            "log2 centered ratio",
            [rows[i] for i in select],
            features[keep].tolist(),
            centered(y[:, keep]),
            adj,
            note="Bacterial genera, confidence ≥0.8. ASV library size 10000. No age or sex. Beijing subset nested within shared regions.",
            entity="sample ID",
        )


def ibd():
    r = one("c9b6f3")
    path = Path(os.getenv("IBDOME", str(pt(r))))
    d = sqlite3.connect(path.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    a = d.execute(
        """select d.sample_id,u.subject_id,u.dataset,u.disease,s.sampling_procedure,d.asv_id,d.taxonomy,d.raw_counts from data_16s d join samples s using(sample_id) join subjects u using(subject_id) order by 1,6"""
    ).fetchall()
    ms = {}
    tax = {}
    yy = collections.defaultdict(dict)
    for sample, don, center, dis, loc, k, t, n in a:
        assert loc == "stool" and k not in yy[sample] and n >= 0 and int(n) == n
        assert k not in tax or tax[k] == t
        tax[k] = t
        yy[sample][k] = int(n)
        ms[sample] = dict(
            sample=hashlib.sha256(sample.encode()).hexdigest()[:16],
            donor=hashlib.sha256(don.encode()).hexdigest()[:16],
            arm="case"
            if dis == "Crohn's disease"
            else "control"
            if dis == "non-IBD"
            else "missing",
            center=center,
            file_id=r["file_id"],
        )
    assert len(a) == 27 * 756 and len(set(v["donor"] for v in ms.values())) == 27
    keys = sorted(tax)
    mat = np.array([[yy[s][k] for k in keys] for s in ms])
    meta = list(ms.values())
    assert mat.shape == (27, 756) and mat.sum(1).min() > 0
    save("tables/IBDome_16S_samples.tsv", [dict(**q, depth=n) for q, n in zip(meta, mat.sum(1))])
    save("tables/IBDome_16S_taxa.tsv", [dict(asv=k, taxonomy=t) for k, t in sorted(tax.items())])

    def genus(x):
        m = re.search("; g__([^;]+)", x)
        if m and not re.search("unknown|uncultured|unclassified", m[1], re.I):
            return m[1]

    ranks = [genus(tax[k]) for k in keys]
    labs = np.array(sorted(set(ranks) - {None}))
    v = np.column_stack([mat[:, np.array(ranks) == k].sum(1) for k in labs])
    np.savez_compressed("tables/IBDome_16S.npz", raw=mat, genus=v, labels=labs)
    ix = [i for i, q in enumerate(meta) if q["arm"] != "missing"]
    Y = v[ix]
    keep = (Y > 0).mean(0) >= 0.2
    submit(
        "CD_IBDome_16S",
        "专题资源/IBDome",
        "16S",
        "02.01",
        "stool",
        "Crohn disease vs non-IBD",
        "log2 centered ratio",
        [meta[i] for i in ix],
        labs[keep].tolist(),
        centered(Y[:, keep]),
        "center",
        note="Source counts aggregated by annotated genus. One missing diagnosis excluded. Non-IBD controls, not assumed healthy.",
    )


def mash():
    p = "ArrayExpress/E-MTAB-14061"
    ff = F[p]
    sdr = read(cpath(next(r for r in ff if r["name"].endswith("sdrf.txt"))))
    md = {r["Source Name"]: r for r in sdr}
    r = files(p)[0]
    with op(r) as f:
        a = csv.reader(f, delimiter="\t")
        ids = next(a)
        lines = list(a)
    s = [v[0] for v in lines]
    X = np.array([v[1:] for v in lines], int)
    assert X.shape[1] == len(ids) and X.min() >= 0
    feats = np.array([hashlib.sha256(k.encode()).hexdigest()[:20] for k in ids])
    assert len(set(feats)) == len(ids)
    records = []
    for k, x in zip(s, X):
        m = md[k]
        records.append(
            dict(
                sample=k,
                donor=m["Characteristics[participant id]"],
                time=m["Factor Value[time]"],
                file_id=r["file_id"],
                depth=x.sum(),
                numASV=sum(x > 0),
            )
        )
    save("tables/MASH_16S_samples.tsv", records)
    np.savez_compressed("tables/MASH_16S.npz", counts=X, asv=feats)
    for week in ("12", "24"):
        common = set.intersection(
            *[
                {
                    v["donor"]
                    for v in records
                    if v["donor"].startswith("PartID_")
                    and v["time"] == t
                    and int(v["depth"]) >= 1000
                }
                for t in ("0", week)
            ]
        )
        sel = [
            i for i, u in enumerate(records) if u["donor"] in common and u["time"] in ("0", week)
        ]
        meta = [
            dict(**records[i], arm="case" if records[i]["time"] == week else "control") for i in sel
        ]
        y = X[sel]
        keep = (y > 0).mean(0) >= 0.25
        submit(
            "MASH_16S_w" + week,
            p,
            "16S",
            "02.06",
            "stool",
            "week " + week + " vs baseline",
            "paired log2 centered ratio",
            meta,
            feats[keep].tolist(),
            centered(y[:, keep]),
            paired=True,
            method="paired_t",
            note="ASV IDs are SHA256 prefixes. Low-energy dietary intervention, no untreated arm. Shared participants across times.",
        )


def ena():
    samples = []
    for p in ("ENA/PRJEB8463", "ENA/PRJNA316126"):
        for r in files(p):
            with op(r) as f:
                t = csv.reader(f, delimiter="\t")
                head = next(t)
                x = list(t)
            keys = [v[0] for v in x]
            y = np.array([v[1:] for v in x], int).T
            assert len(head[1:]) == len(y) and y.min() >= 0
            np.savez_compressed(
                "tables/" + r["name"] + ".npz",
                counts=y,
                taxa=np.array(keys),
                samples=np.array(head[1:]),
            )
            for donor, v in zip(head[1:], y):
                k = v[v > 0]
                prob = k / k.sum() if len(k) else None
                samples.append(
                    dict(
                        project=p,
                        file_id=r["file_id"],
                        profile=r["name"],
                        sample=donor,
                        depth=v.sum(),
                        labels_present=len(k),
                        label_entropy=-(prob * np.log(prob)).sum() if len(k) else "",
                    )
                )
    save("tables/ENA_profiles.tsv", samples)


if __name__ == "__main__":
    for fun in [gsa, ibd, mash, ena]:
        try:
            fun()
        except Exception:
            import traceback

            traceback.print_exc()
