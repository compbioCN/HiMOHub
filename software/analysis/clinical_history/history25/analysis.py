"""Quiet tissue, stratified by local baseline involvement."""

from extract import *
from scipy.stats import t as student
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

vis = {"100833": (6, 22), "112366": (8, 44), "139179": (26, 52), "282122": (1, None)}
k = ["who", "site"]


def save(df, key):
    df.to_csv(O / ("History25_" + key + ".tsv"), sep="\t", index=False, float_format="%.10g")


def source():
    meta, x = pd.read_pickle(Q / "bulk.pkl")
    h = pd.read_pickle(W / "core22/private/measurements.pkl")[1]
    meta["282122"] = h[["who", "site", "week", "active", "dx"]].rename(columns={"active": "score"})
    unit = pd.read_table(W / "perstudy/units.tsv")
    u = unit[unit.project == "GEO/GSE282122"]
    rows = np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
    assert len(rows) == 23031807 and u.keep.sum() == 746981
    np.testing.assert_array_equal(np.searchsorted(rows, u[["start", "stop"]]), u[["a", "b"]].values)
    raw, dep = pd.read_pickle(W / "phenotype/private/sum_counts.pkl")
    assert raw.index.equals(u.index) and u.keep.loc[h.index].sum() > 0
    y = np.log2(1 + 1e6 * raw.div(dep, axis=0)).loc[h.index]
    pd.testing.assert_frame_equal(y, pd.read_pickle(W / "phenotype/private/UMI.pkl"))
    x["282122"] = y
    cat = (
        pd.read_table(W / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
    )
    assert len(cat) == 85
    ex = (
        pd.read_table(W / "core22/public/Bowel_genes.tsv")
        .set_index("program")
        .genes.str.split("|")
        .to_dict()
    )
    ex = {
        k: v
        for k, v in ex.items()
        if k not in ["Myeloid", "Cytotoxic", "IFN", "Colonic", "Matrix", "Homing", "Early", "IDO"]
    }
    add = {
        "Gland repair": "TFF1 TFF2 MUC5AC MUC6 AQP5 CLDN18 KRT7 PGC",
        "Regenerative keratins": "KRT6A KRT6B KRT16 KRT17 KRT23 KRT7 KRT80",
        "Crypt cycling": "MKI67 TOP2A PCNA CENPF UBE2C CDK1",
        "Brush border": "SI FABP1 FABP2 APOA1 APOA4 ALPI ANPEP DPP4",
        "Mucus": "TFF3 MUC2 FCGBP CLCA1 SPINK4 ZG16 AGR2",
        "Collagens": "COL1A1 COL1A2 COL3A1 COL5A1 COL5A2 COL6A1 COL6A2",
        "Stromal injury": "FAP WNT2B WNT5A IL11 OSMR PDPN THY1 IL13RA2",
        "Class II": "HLA-DRA HLA-DPA1 HLA-DPB1 HLA-DRB1 CD74 CIITA",
        "C1Q": "C1QA C1QB C1QC",
        "Neutrophils": "FCGR3B CXCR1 CXCR2 CSF3R S100A8 S100A9 FPR1",
        "Th17 effectors": "IL17A IL17F IL22 CCL20 IL23A IL26",
        "Lymphoid chemokines": "CXCL13 CCL19 CCL21 CXCR5 CCR7",
        "Endothelial adhesion": "SELE ICAM1 VCAM1 SELP MADCAM1",
        "Bile acid uptake": "SLC10A2 FABP6 SLC51A SLC51B NR1H4",
        "Mitochondrial metabolism": "PPARGC1A PPARA CPT1A ACADM ACADL HMGCS2 PDK4",
        "Junctions": "OCLN TJP1 TJP2 CLDN3 CLDN4 CDH1",
    }
    ex.update({k: v.split() for k, v in add.items()})
    assert not set(ex) & set(cat)
    genes = sorted(
        set.intersection(
            *[
                set(y.columns[y.notna().all() & (y[meta[c].week == 0].std() > 0.05)])
                for c, y in x.items()
            ]
        )
    )
    sets = {}
    for bank, L in [("Atlas", cat), ("Tissue", ex)]:
        for name, g in L.items():
            good = [v for v in g if v in genes]
            sets[name if name not in genes else name + " program"] = [
                bank,
                len(g),
                len(good),
                len(good) >= max(3, len(g) / 2),
                "|".join(good),
            ]
    sig = pd.DataFrame.from_dict(
        sets, orient="index", columns="family candidates measured tested genes".split()
    ).rename_axis("program")
    save(sig.reset_index(), "membership")
    cols = sig.index[sig.tested].tolist()
    print(len(genes), len(cols))
    assert not set(cols) & set(genes)
    data = []
    for c, (mid, last) in vis.items():
        t = meta[c].copy()
        assert x[c].index.equals(t.index) and not t.duplicated(k + ["week"]).any()
        t["study"] = "GSE" + c
        t["pid"] = t.study + "_" + t.who.astype(str)
        if "dx" not in t:
            t["dx"] = "CD"

        def z(y):
            b = y[t.week == 0]
            return (y - b.mean()) / b.std()

        v = z(x[c][genes])
        p = z(pd.DataFrame({s: v[sig.at[s, "genes"].split("|")].mean(axis=1) for s in cols}))
        assert np.isfinite(p).all().all()
        t = t.join(p).join(v)

        def lookup(w):
            s = t.loc[t.week.eq(w), k + ["score"]].set_index(k).score
            return s.reindex(pd.MultiIndex.from_frame(t[k])).values

        t["baseline"] = lookup(0)
        t["quietIndex"] = lookup(mid)
        t["nextScore"] = lookup(last)
        t["prior"] = np.where(t.baseline.notna(), (t.baseline > 0) * 1.0, np.nan)
        t["next"] = np.where(t.nextScore.notna(), (t.nextScore > 0) * 1.0, np.nan)
        t["visit"] = np.select(
            [t.week.eq(mid), t.week.eq(last), t.week.eq(0)],
            ["Index", "Late", "Baseline"],
            default="Other",
        )
        data.append(t)
    d = pd.concat(data, ignore_index=True)
    d[["ind", "maint"]] = d[["ind", "maint"]].fillna(0)
    d["ileum"] = d.site.str.lower().str.contains("ileum").astype(int)
    pd.to_pickle((d, cols, genes, sig), Q / "joint.pkl")
    return d, cols, genes, sig


def design(t, mode="main"):
    controls = t[["ind"]].copy()
    if mode in ["late", "risk"]:
        controls["maint"] = t.maint
    if mode == "risk":
        controls["prior"] = t.prior
    if mode == "active":
        controls["active"] = (t.score > 0).astype(int)
    fx = [t.study + ":" + t.site, t.dx] if mode != "risk" else [t.study, t.ileum]
    if mode == "paired":
        fx.append(t.pid)
    X = np.ones((len(t), 1))
    co = pd.concat([controls] + [pd.get_dummies(g, dtype=float) for g in fx], axis=1).to_numpy(
        float
    )
    for z in co.T:
        a = np.column_stack([X, z])
        if np.linalg.matrix_rank(a) > X.shape[1]:
            X = a
    return X


def model(t, cols, mode):
    X = np.column_stack([t.prior, design(t, mode)])
    y = t[cols].to_numpy(float)
    group = pd.get_dummies(t.pid, dtype=float).to_numpy()
    w = 1 / t.groupby("pid").pid.transform("size").to_numpy(float)
    n, p = X.shape
    g = group.shape[1]
    assert np.linalg.matrix_rank(X) == p and n > p and g > 3
    A = np.linalg.solve((X.T * w) @ X, X.T * w)
    b = A @ y
    e = (group.T * A[0]) @ (y - X @ b)
    se = np.sqrt((e * e).sum(axis=0) * (g / (g - 1)) * ((n - 1) / (n - p)))
    z = student.ppf(0.975, g - 1)
    r = sm.WLS(y[:, 0], X, weights=w).fit(
        cov_type="cluster", cov_kwds={"groups": t.pid}, use_t=True
    )
    np.testing.assert_allclose([r.params[0], r.bse[0]], [b[0, 0], se[0]], atol=1e-9)
    return pd.DataFrame(
        dict(
            feature=cols,
            beta=b[0],
            lo=b[0] - z * se,
            hi=b[0] + z * se,
            p=2 * student.sf(abs(b[0] / se), g - 1),
        )
    )


def main():
    d, cols, genes, sig = source() if len(sys.argv) == 1 else pd.read_pickle(Q / "joint.pkl")
    m = d[(d.visit == "Index") & d.prior.notna() & (d.score == 0)]
    a, b, c, h = ["GSE" + g for g in vis]
    bk = m[m.study != h]
    la = d[(d.visit == "Late") & d.prior.notna() & (d.score == 0)]
    print(len(m), m.pid.nunique(), m.prior.sum())
    pair = m[m.groupby("pid").prior.transform("nunique") == 2]
    tests = [
        ("All", m, "main"),
        ("Bulk", bk, "main"),
        (a, m[m.study == a], "main"),
        (b, m[m.study == b], "main"),
        (h, m[m.study == h], "main"),
        ("Other studies", m[m.study != a], "main"),
        ("Paired", pair, "paired"),
        ("Later bulk", la, "late"),
        ("Inactive twice", la[la.quietIndex.eq(0)], "late"),
    ]
    fits = []
    ctx = []
    gg = []
    for code, t, mode in tests:
        print(code, len(t), t.pid.nunique(), int(t.prior.sum()))
        ctx.append(
            dict(
                contrast=code,
                studies="|".join(t.study.unique()),
                sites=len(t),
                people=t.pid.nunique(),
                priorSites=int(t.prior.sum()),
                quietSites=int((1 - t.prior).sum()),
                priorPeople=t[t.prior == 1].pid.nunique(),
                quietPeople=t[t.prior == 0].pid.nunique(),
                both=int((t.groupby("pid").prior.nunique() == 2).sum()),
            )
        )
        u = model(t, cols + genes, mode)
        u["contrast"] = code
        u["family"] = u.feature.map(sig.family).fillna("Gene")
        u["q"] = u.groupby("family").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
        fits.append(u.iloc[: len(cols)])
        gg.append(u.iloc[len(cols) :])
    p = pd.concat(fits).rename(columns={"feature": "program"})
    g = pd.concat(gg).rename(columns={"feature": "gene"})
    save(pd.DataFrame(ctx), "context")
    save(p, "programs")
    g.to_pickle(Q / "complete.pkl")

    def top(y):
        return y[y.contrast == "All"].nsmallest(14, "p").round(5)

    print(top(p).to_string(index=False))
    print(top(g).to_string(index=False))
    print(g.groupby("contrast").q.min())


if __name__ == "__main__":
    main()
