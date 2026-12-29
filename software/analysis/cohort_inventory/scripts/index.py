from common import *
from concurrent.futures import ProcessPoolExecutor


def work(arg):
    key, j, d = arg
    z, m, qc, g, C = prepare(arg)
    name = pref(key, j)
    proj = z["source"]
    obs = []
    sub = []
    cell = []
    for i, x in enumerate(m):
        lin = x["lineage"]
        parent = lin.split("|")[0]
        q = qc[x["donor"]]
        status = (
            "subtype"
            if key == "fine" and parent not in mix and "|" in lin
            else "mixed"
            if parent in mix
            else "broad"
        )
        subject = x.get("pair", "") or x.get("subject", "") or x["donor"]
        ok = int(int(q["kept"]) >= 100 and int(x["cells"]) >= 20 and int(x["umi"]) >= 10000)
        obs.append(
            dict(
                record=name + "_" + str(i),
                dataset=name,
                contrast=j,
                layer=key,
                level=status,
                project=proj,
                block=block(j, proj),
                disease_id=z["disease_id"],
                tissue=z["tissue"],
                suspension=z["suspension"],
                lineage=parent,
                group_name=populations(lin),
                label=lin,
                donor=x["donor"],
                subject=subject,
                arm=x["arm"],
                cells=x["cells"],
                umi=x["umi"],
                kept=q["kept"],
                passed=ok,
                adjust=z["adjust"],
                row=i,
            )
        )
    for (l,), rows in group(obs, "label").items():
        ok = [x for x in rows if x["passed"]]
        sub.append(
            dict(
                dataset=name,
                label=l,
                level=rows[0]["level"],
                parent=rows[0]["lineage"],
                group_name=rows[0]["group_name"],
                profiles=len(rows),
                passed=len(ok),
                subjects=len({r["subject"] for r in ok}),
                n1=sum(r["arm"] == "case" for r in ok),
                n0=sum(r["arm"] == "control" for r in ok),
                cells=sum(int(r["cells"]) for r in rows),
            )
        )
    if key != "fine":
        for a in read(d / "cell_types.tsv"):
            cell.append(
                dict(
                    dataset=name,
                    donor=a["donor"],
                    arm=a["arm"],
                    label=a["cell_type"],
                    lineage=a["lineage"],
                    cells=a["kept"],
                )
            )
    audit = dict(
        dataset=name,
        contrast=j,
        layer=key,
        project=proj,
        disease_id=z["disease_id"],
        tissue=z["tissue"],
        diagnosis=z["case_label"],
        selection=z["selection"],
        adjust=z["adjust"],
        mode=z["suspension"],
        profiles=len(obs),
        symbols=len(g),
        cells=sum(int(x["cells"]) for x in obs),
        path=str(d.relative_to(here.parent)),
        sha=sha(d / "counts.npz"),
        feature_sha=sha(d / "features.tsv.gz"),
        meta_sha=sha(d / "pseudobulk.tsv"),
        description_only=int(desc(key, j)),
    )
    return audit, obs, sub, cell, g


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as pool:
        res = list(pool.map(work, folders()))
    ts, obs, sub, cell, genes = zip(*res)
    save("matrix/sources.tsv", ts)
    for n, x in zip(["profiles.tsv.gz", "strata.tsv", "author_labels.tsv.gz"], [obs, sub, cell]):
        save("matrix/" + n, itertools.chain.from_iterable(x))
    a = Counter(k for g in genes for k in g)
    save("matrix/genes.tsv", ({"gene": g, "n": n} for g, n in a.most_common()))
    print(
        len(ts),
        len(a),
        len(set.intersection(*map(set, genes))),
        sum(map(len, obs)),
        sum(map(len, cell)),
    )
