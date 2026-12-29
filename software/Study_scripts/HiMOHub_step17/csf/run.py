from perstudy import service as s
import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats

D = Path(__file__).resolve().parent
R = D.parents[1]
F = R / "HiMOHub_phase3/inventory"
u = pd.read_table(R / "HiMOHub_step14/perstudy/units.tsv")
fi = pd.read_table(F / "files.tsv", usecols=["file_id", "name"]).set_index("file_id")
gs = (
    pd.read_table(F / "gsm_file_links.tsv", dtype=str, keep_default_na=False)
    .drop_duplicates("file_id")
    .set_index("file_id")
)
groups = {
    "S34": "CXCL9 CXCL10 S100A12 CXCL8",
    "S100": "S100A8 S100A9 S100A12 VCAN FCN1",
    "Lipid": "APOE LPL TREM2 GPNMB APOC1 LIPA",
    "Resident": "FOLR2 LYVE1 MRC1 CD163 SELENOP",
    "C1Q": "C1QA C1QB C1QC",
    "Effector": "GNLY PRF1 GZMB GZMA GZMH CCL5",
}
genes = list(dict.fromkeys(" ".join(groups.values()).split()))
codes = pd.read_table(
    R / "HiMOHub_step8/core/clinical.tsv.gz", usecols=["donor", "project"]
).dropna()
seen = set()
records = []
res = []
source = []
coverage = []
names = set()
files = set()
for i in [50, 69, 86]:
    info = s.info(i)
    pr = info["project"].split("/")[-1]
    current = set(codes.loc[codes.project == info["project"], "donor"])
    assert not seen.intersection(current)
    seen.update(current)
    idx = np.load(D.parent / "study/index" / str(i) / "index.npz")
    a = idx["group"]
    don = idx["unit"]
    line = idx["lineage"]
    assert "Monocytes" in info["fields"]["lineage"][1]["label"]
    val = np.zeros((len(a), len(genes)))
    va = []
    lookup = {}
    for unit, o, n in s._UNITS[i]:
        file = u.loc[unit, "file_id"]
        name = fi.loc[file, "name"]
        gsm, key = name.split("_")[:2]
        assert file not in files and gsm not in names
        names.add(gsm)
        files.add(file)
        v = s.path(i) / str(unit)
        ptr, rr, z = [np.load(v / (b + ".npy"), mmap_mode="r") for b in ("ptr", "row", "value")]
        for j, g in enumerate(genes):
            x = s._GENEMAP[g]
            sl = slice(ptr[x], ptr[x + 1])
            val[o + rr[sl], j] = z[sl]
        dd = np.unique(don[o : o + n])
        assert len(dd) == 1
        if dd[0] >= 0:
            code = (key, name.split("_")[2] if i == 69 else "")
            if dd[0] in lookup:
                assert lookup[dd[0]] == code
            lookup[dd[0]] = code
        assert len(np.unique(a[o : o + n])) == 1
        case = (
            a[o] in [1, 3]
            if i == 50
            else gs.loc[file, "disease_id"] == "04.01"
            if i == 69
            else key.startswith("MS")
        )
        if i == 50:
            assert case == (gs.loc[file, "group_label"] != "comparator")
        if i == 69:
            assert (gs.loc[file, "group_label"] == "case") == (a[o] in [1, 4])
        site = int("_CSF_" in name)
        assert site == int(a[o] >= {50: 2, 69: 3, 86: 1}[i])
        if site == 0:
            assert "_PB" in name
        va.extend([(site, case)] * n)
    assert len(set(lookup.values())) == len(lookup)
    site, case = np.array(va).T

    def pairs(z):
        t = [set(don[z & (site == j) & (don >= 0)]) for j in [0, 1]]
        return sorted(t[0] & t[1])

    ids = pairs(case == 1)
    print(pr, len(ids), len(pairs(case >= 0)), flush=True)
    coverage.append(
        dict(
            project=pr,
            block=u[u.id == i].block.iloc[0],
            files=len(s._UNITS[i]),
            all_pairs=len(pairs(case >= 0)),
            cases=len(ids),
            named_cells=len(a),
        )
    )
    for pop, keep in [("All", line >= 0), ("MonoMac", line == 1)]:
        sub = [
            d for d in ids if min([np.sum((don == d) & keep & (site == j)) for j in [0, 1]]) >= 20
        ]
        print(pop, len(sub))
        scores = []
        npos = []
        for k in [0, 1]:
            means = []
            pos = []
            for d in sub:
                z = (don == d) & (site == k)
                q = z & keep
                means.append(val[q].mean(0))
                pos.append((val[q] > 0).sum(0))
            means = pd.DataFrame(means, columns=genes)
            scores.append(means)
            npos.append(pd.DataFrame(pos, columns=genes))
            if pop == "All":
                mask = np.isin(don, sub) & (site == k)
                for g, mem in groups.items():
                    ix = [genes.index(h) for h in mem.split()]
                    w = np.expm1(val[:, ix]).sum(1)
                    for l in [0, 1]:
                        source.append(
                            dict(
                                project=pr,
                                site=["Blood", "CSF"][k],
                                panel=g,
                                lineage=["T", "MonoMac"][l],
                                pairs=len(sub),
                                positive=int((w[mask] > 0).sum()),
                                share=w[mask & (line == l)].sum() / w[mask].sum()
                                if w[mask].sum()
                                else None,
                            )
                        )
        if len(sub) < 3:
            continue
        for k in (0, 1):
            coverage[-1][pop + ["_blood", "_csf"][k]] = int(
                np.sum(keep & (site == k) & np.isin(don, sub))
            )
            if pop == "MonoMac":
                raw = scores[k].copy()
                for gene, mm in groups.items():
                    raw[gene] = raw[mm.split()].mean(1)
                records.append(
                    raw.assign(project=pr, site=["Blood", "CSF"][k], pair=np.arange(len(raw)))
                )
        for label, mem in list(groups.items()) + [(g, g) for g in genes]:
            f = mem.split()
            b, c = [x[f].mean(1) for x in scores]
            dif = c - b
            nz = [int((x[f].sum(axis=1) >= 3).sum()) for x in npos]
            test = stats.ttest_1samp(dif, 0)
            ci = test.confidence_interval()
            res.append(
                dict(
                    sign_p=stats.binomtest(int((dif > 0).sum()), int((dif != 0).sum())).pvalue
                    if (dif != 0).any()
                    else 1,
                    increased=int((dif > 0).sum()),
                    decreased=int((dif < 0).sum()),
                    project=pr,
                    population=pop,
                    feature=label,
                    kind="panel" if label in groups else "gene",
                    n=len(sub),
                    blood=b.mean(),
                    csf=c.mean(),
                    blood_supported=nz[0],
                    csf_supported=nz[1],
                    delta=dif.mean(),
                    lo=ci.low,
                    hi=ci.high,
                    p=test.pvalue if dif.std() else 1,
                )
            )
out = pd.DataFrame(res)
out["q"] = out.groupby("kind").p.transform(stats.false_discovery_control)
out["sign_q"] = out.groupby("kind").sign_p.transform(stats.false_discovery_control)
for key, w in [
    ("paired", out),
    ("coverage", pd.DataFrame(coverage)),
    ("source", pd.DataFrame(source)),
]:
    w.to_csv(D / "public" / (key + ".tsv"), index=False, sep="\t", float_format="%.8g")
pd.concat(records).to_pickle(D / "local.pkl")
print(
    out.query("population=='MonoMac' and kind=='panel'")[
        ["project", "feature", "n", "delta", "q"]
    ].round(4)
)
print(
    out.query("population=='MonoMac' and kind=='gene' and q<.05")
    .groupby("project")
    .feature.agg(list)
    .to_dict()
)
