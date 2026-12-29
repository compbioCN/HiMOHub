"""Additional independent paired ArrayExpress cohorts."""

from analyze import *

f = pd.read_table(R / "source_registry/tables/manifest.tsv", dtype=str, keep_default_na=False)


def path(k, suffix):
    t = f[f.projects.eq("ArrayExpress/E-MTAB-" + str(k)) & f.name.str.endswith(suffix)]
    assert len(t) == 1
    return t.iloc[0].path


def metadata(k):
    m = pd.read_table(path(k, "sdrf.txt"), dtype=str, keep_default_na=False)
    m.columns = m.columns.str.replace(r"^Characteristics\[(.+)\]$", r"\1", regex=True)
    assert m["Source Name"].is_unique
    return m.set_index("Source Name")


m = metadata(11144)
m = m[m.disease.eq("generalized pustular psoriasis")].copy()
X = pd.read_table(path(11144, "counts_matrix_GPP_allGenes.txt"), index_col=0)
assert X.index.is_unique and set(X.columns) == set(m.index) and X.shape[1] == 49
en = (
    pd.read_table(R / "reference_atlas/core/ensembl.tsv")
    .drop_duplicates("gene", keep=False)
    .drop_duplicates("id", keep=False)
    .set_index("id")
    .gene
)
X = np.log2(1 + 1e6 * X / X.sum())
X.index = X.index.map(en)
X = X[X.index.isin(set(sum(panels.values(), [])))].T
m["week"] = m["Factor Value[time]"].replace("", 0).astype(int)
assert m[m.week.eq(0)]["Factor Value[compound]"].eq("none").all()
assert m[m.week.gt(0)]["Factor Value[compound]"].eq("spesolimab").all()
m["site"] = m["sampling site"].replace("", "blood")
X = X.loc[m.index].set_index([m.individual, m.week, m.site])
assert X.index.is_unique
gpp = {}
res = []
for site in ("blood", "lesion"):
    ref = X.xs((0, site), level=(1, 2))
    assert len(ref) == 7
    gpp[site] = score(X.xs(site, level=2), ref)
    for k in ("Local", "Early", "S100", "Tcell"):
        row = gpp[site][k].unstack()
        dif = row[1] - row[0]
        assert len(dif) == 7 and dif.notna().all()
        res.append(
            dict(
                study="E-MTAB-11144",
                material=site,
                panel=k,
                n=7,
                decreased=int((dif < 0).sum()),
                median=dif.median(),
                p=st.wilcoxon(dif).pvalue,
            )
        )
s = pd.DataFrame(res)
s["q"] = adj(s)
write(s, "gpp")
print(s.round(3))
pd.to_pickle(gpp, C / "gpp.pkl")
m = metadata(3201)
a = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
a = a[a.platform.isin(["GPL96", "GPL571", "GPL570"])].groupby("feature").symbol.agg(list)
common = a[a.map(lambda x: len(x) == 3 and len(set(x)) == 1)].map(lambda x: x[0])
T = pd.concat(
    [
        pd.read_table(path(3201, file), skiprows=[1], index_col=0)
        for file in ["01_comp_sf.txt", "02_comp_pb.txt"]
    ],
    axis=1,
)
T.columns = T.columns.str.upper().str.replace("-", "_")
assert set(m.index) == set(T.columns) and T.columns.is_unique and T.index.is_unique
mp = common[common.index.isin(T.index) & common.isin(set(sum(panels.values(), [])))]
assert set(panels["Local"]) <= set(mp)
mp.to_csv(C / "map3201.tsv", sep="\t")
Y = T.loc[mp.index].groupby(mp).median().T
m = m[m.disease.eq("psoriatic arthritis")].copy()
Y = Y.loc[m.index].set_index([m.individual, m["organism part"]])
assert Y.index.is_unique and len(Y) == 10
psa = {site: score(Y.xs(site, level=1)) for site in ["synovial fluid", "peripheral blood"]}
pd.to_pickle((X, Y), C / "ae.pkl")
D = pd.read_pickle(C / "score.pkl")
counts = []
for study, dx, site, u, v in [
    ("E-MTAB-11144", "GPP", "skin", gpp["lesion"].xs(0, level=1), gpp["blood"].xs(0, level=1)),
    ("E-MTAB-3201", "PsA", "synovial", psa["synovial fluid"], psa["peripheral blood"]),
]:
    assert set(u.index) == set(v.index)
    d = classify(u.join(v.add_prefix("b_")))
    D[dx] = d
    r = st.pearsonr(d.Local, d.b_Local)
    h = d.local_high
    o = d.blood_low
    counts.append(
        dict(
            study=study,
            disease=dx,
            site=site,
            n=len(d),
            local_high_blood_low=int((h & o).sum()),
            local_high_other=int((h & ~o).sum()),
            other_blood_low=int((~h & o).sum()),
            other_other=int((~h & ~o).sum()),
            paired_r=r.statistic,
            paired_p=r.pvalue,
        )
    )
c = pd.read_table(P / "cohorts.tsv")
s = pd.concat([c[c.study.str.startswith("GSE")], pd.DataFrame(counts)], ignore_index=True)
from statsmodels.stats.proportion import proportion_confint

s["share"] = s.local_high_blood_low / s.n
s["lo"], s["hi"] = proportion_confint(s.local_high_blood_low, s.n, method="wilson")
write(s, "cohorts")
print(s.tail(2).round(3).to_string(index=False))
pd.to_pickle(D, C / "score.pkl")
# Protein-only Lee grade study. Restrict to individuals with both serum and urine.
m = metadata(11972)
t = (
    pd.read_table(path(11972, "processed_data.txt"), thousands=",")
    .dropna(axis=0, how="all")
    .dropna(axis=1, how="all")
    .set_index("Reporter Name")
    .drop(columns=["UniProt protein accession"])
)
t.columns = t.columns.str.split(":").str[0]
assert set(t.columns) == set(m.index) and t.columns.is_unique and t.shape == (9, 96)
m = m[m["disease staging"].isin(["GI-GII", "GIII-GV"])].copy()
assert (
    len(m) == 64
    and (m.groupby("individual")[["age", "sex", "disease staging"]].nunique() == 1).all().all()
)
t = t.T.loc[m.index].set_index([m.individual, m["organism part"]])
assert t.index.is_unique
grade = m.groupby("individual")["disease staging"].first().eq("GIII-GV").astype(float)
assert grade.sum() == 16
t1 = t.xs("urine", level=1).loc[grade.index]
t2 = t.xs("blood serum", level=1).loc[grade.index]
print("variability", t1.nunique().to_list(), t2.nunique().to_list())
pd.to_pickle((t1, t2, grade, m), C / "igan.pkl")
