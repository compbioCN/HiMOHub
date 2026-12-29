"""Read local GEO matrices and join samples by accession or verified column keys."""

from inspect_meta import *
import collections, json, csv, gzip, re

P = D / "public"
Q = D / "private"
skin = pd.read_pickle(V / "resolution/private/scores.pkl")
annotation = pd.read_table(R / "study_harmonization/bulk/array_map.tsv.gz", dtype=str)
ref = (
    pd.read_table(R / "reference_atlas/core/ensembl.tsv")
    .drop_duplicates("id", keep=False)
    .set_index("id")
    .gene
)
T = pd.read_table(V / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
panels = {
    k: T[v]
    for k, v in {
        "Stress": "Epithelial stress",
        "Myeloid": "S100 response",
        "IFN": "IFN response",
        "Cytotoxic": "Cytotoxicity",
        "Cornified": "Cornification",
    }.items()
}
freq = collections.Counter(sum(panels.values(), []))
panels = {k: [g for g in v if freq[g] == 1] for k, v in panels.items() if k != "Cornified"}
panels.update(
    Effector="GZMA GZMB GZMH PRF1 GNLY CCL5".split(),
    Tcell="CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7".split(),
    MNP="TYROBP FCER1G CSF1R AIF1 LST1".split(),
    OAS="IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1".split(),
    Ig="IGHA1 IGHG1 IGHM JCHAIN MZB1".split(),
    Stromal="COL1A1 COL1A2 DCN LUM COL3A1 COL6A1".split(),
    Homing="CCL19 CCL21 CXCL12".split(),
    MMP="MMP1 MMP3 MMP9 MMP14 TIMP1".split(),
)
allg = set(sum(panels.values(), []))
studies = [
    "24742",
    "45867",
    "97165",
    "172188",
    "198520",
    "112366",
    "92415",
    "139179",
    "118243",
    "287022",
]
out = {}
genes = {}
cov = []


def metadata(k, h, g):
    a = pd.DataFrame(index=g.index)
    a["who"] = g.donor_id
    a["site"] = "synovium"
    a["response"] = g.response_raw
    a["arm"] = "Active"
    a["ref"] = False
    a["severity"] = np.nan
    sx = pd.DataFrame(
        [
            {v.split(": ", 1)[0]: v.split(": ", 1)[1] for v in json.loads(s) if ": " in v}
            for s in g.characteristics_json
        ],
        index=g.index,
    )

    def val(s):
        return pd.to_numeric(sx[s], errors="coerce")

    if k == "198520":
        a["visit"] = g.time_raw.map({"Pre": 0, "Post": 12})
        a["severity"] = val("das28 score")
        a["drug"] = g.treatment_raw
        a["inflam"] = val("inflammatory score")
        a["articulation"] = sx["location of joint biopsy"]
        assert (
            g.groupby("donor_id").age_raw.nunique().max()
            == g.groupby("donor_id").sex.nunique().max()
            == 1
        )
    elif k == "97165":
        a["visit"] = g.time_raw.map({"Baseline": 0, "6 mo tDMARD": 6})
    elif k == "172188":
        a["visit"] = g.time_raw.map({"Week 0": 0, "Week 16": 16})
        a["severity"] = np.where(a.visit == 0, val("das28crp w0"), val("das28crp w16"))
    elif k in ["24742", "45867"]:
        f = g.title if k == "24742" else pd.Series(h["!Sample_description"][0], index=g.index)
        a["who"] = f.str.split(" ").str[0]
        a["drug"] = a.who.str.replace("[0-9]", "", regex=True)
        a["visit"] = f.str.split(" ").str[1].map({"T0": 0, "T12": 12})
        assert g.groupby(a.who).sex.nunique().max() == g.groupby(a.who).age_raw.nunique().max() == 1
        if k == "45867":
            a["severity"] = val("disease activity score (das)-28crp")
    elif k == "112366":
        a["site"] = "ileum"
        a["visit"] = g.time_raw.map({"I-WK0": 0, "I-WK8": 8, "M-WK44": 44, "Normal": -1})
        a["arm"] = sx.treatment_induction.map(
            {"Pbo": "Placebo", "Ust": "Active", "Normal": "Healthy"}
        )
        a["severity"] = val("ileum ses-cd score")
        a["maint"] = sx.treatment_maintenance
    elif k == "92415":
        a["site"] = "colon"
        a["visit"] = g.time_raw.map({"Week 0": 0, "Week 6": 6, "Healthy": -1})
        a["arm"] = g.treatment_raw.replace({"golimumab": "Active"})
        a["severity"] = val("mayo score")
    elif k == "287022":
        a["site"] = "fat"
        a["visit"] = g.time_raw.map({"Baseline": 0, "Week 12": 12, "Control": -1})
        a["ref"] = sx["tissue"] == "Non-Lesional"
        a["arm"] = g.treatment_raw.replace({"Secukinumab": "Active", "Control": "Healthy"})
    elif k == "139179":
        a["site"] = sx["exact location"]
        a["visit"] = g.time_raw.map({"T0": 0, "T26": 26, "T52": 52}).fillna(-1)
        a["severity"] = val("sescd local")
    elif k == "118243":
        a["site"] = "nose"
        a["visit"] = g.time_raw.str.extract(r"\(T([0-9])\)", expand=False).fillna(-1).astype(int)
    assert a[["visit", "arm"]].notna().all().all(), (k, a[a.visit.isna() | a.arm.isna()])
    a = a[(a.visit != -1) & (a.site != "NA")].copy()
    assert not a.who.eq("").any()
    assert a.groupby("who").arm.nunique().max() == 1
    assert not a.duplicated(["who", "site", "visit", "ref"]).any(), (
        k,
        a[a.duplicated(["who", "site", "visit", "ref"])],
    )
    return a


for k in studies:
    files = src[src.projects == "GEO/GSE" + k].original_path.to_list()
    h = collections.defaultdict(list)
    with gzip.open(files[0], "rt") as s:
        for line in s:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(
                (
                    "!Sample_title",
                    "!Sample_geo_accession",
                    "!Sample_description",
                    "!Series_overall_design",
                )
            ):
                z = next(csv.reader([line], delimiter="\t"))
                h[z[0]].append(z[1:])
        m0 = m[m.project == "GEO/GSE" + k].set_index("sample_id")
        g = m0.loc[h["!Sample_geo_accession"][0]]
        assert g.index.is_unique
        a = metadata(k, h, g)
        print(k, "samples", len(g), len(a), "visits", a.visit.value_counts().to_dict(), flush=True)
        if k not in ["97165", "198520", "139179", "287022"]:
            y = pd.read_table(s, comment="!", index_col=0, low_memory=False)
            y.index = y.index.astype(str)
            mp = (
                annotation[
                    annotation.platform.eq(g.platform.iloc[0]) & annotation.symbol.isin(allg)
                ]
                .set_index("feature")
                .symbol
            )
            y = y.loc[y.index.isin(mp.index)]
            if k == "24742":
                assert y.min().min() >= 0
                y = np.log2(y + 1)
            y = y.groupby(mp.reindex(y.index)).median().T
        elif k in ["287022", "139179"]:
            x = pd.read_csv(files[1], index_col=0)
            key = (
                g.title.str.split(";").str[0]
                if k == "139179"
                else pd.Series(h["!Sample_description"][1], index=g.index)
            )
            assert key.is_unique and set(key) == set(x.columns)
            x = x[key].set_axis(g.index, axis=1)
            lab = ref.reindex(x.index.str.split(".").str[0]).values
            if k == "287022":
                assert np.all(x.values >= 0)
                y = np.log2(1 + x.groupby(lab).sum().div(x.sum()) * 1e6).T
            else:
                assert x.min().min() < 0
                y = x.groupby(lab).median().T
        else:
            x = pd.read_table(files[1], index_col=0)
            key = (
                g.title.str.extract(r"\((RA_.+)\)", expand=False)
                if k == "97165"
                else g.title + "_bx"
            )
            assert key.is_unique and set(key) == set(x.columns)
            x = x[key].set_axis(g.index, axis=1)
            assert x.index.is_unique and x.values.min() >= 0
            y = np.log2(1 + x.div(x.sum()) * 1e6).T
    y = y.loc[a.index, y.columns.intersection(allg)]
    genes[k] = y
    base = y.loc[a.visit == 0]
    z = (y - base.mean()) / base.std(ddof=0)
    z = z.loc[:, base.std(ddof=0) > 0.05].replace([np.inf, -np.inf], np.nan).dropna(axis=1)
    for label, gl in panels.items():
        if k not in ["112366", "92415", "139179", "118243"] and label == "Stress":
            continue
        use = [i for i in gl if i in z]
        ok = len(use) >= max(2, len(gl) * 0.6)
        if ok:
            f = z[use].mean(axis=1)
            u = f[a.visit == 0]
            a[label] = (f - u.mean()) / u.std(ddof=0)
        cov.append(
            dict(
                study="GSE" + k,
                program=label,
                available=len(use),
                total=len(gl),
                used=ok,
                genes="|".join(use),
            )
        )
    print({s: len(set(r) & set(z)) for s, r in panels.items()}, flush=True)
    out[k] = a
    pd.to_pickle(out, Q / "scores.pkl")
    pd.to_pickle(genes, Q / "genes.pkl")
pd.DataFrame(cov).to_csv(P / "Recovery_genes.tsv", sep="\t", index=False)
