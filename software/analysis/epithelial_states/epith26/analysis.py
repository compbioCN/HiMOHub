from extract import *
from scipy import stats as st

maincodes = ["201827", "130588", "140684"]
extcodes = ["117239", "69967", "193128", "268958"]
weeks = dict(zip(maincodes, [12, 16, 16]))


def save(x, name):
    x.to_csv(O / ("Skin26_" + name + ".tsv"), sep="\t", index=False, float_format="%.10g")


def sets():
    a = pd.read_table(W / "landscape/catalog.tsv").set_index("short").genes.str.split("|").to_dict()
    tissue = {
        "Reactive keratins": "KRT6A KRT6B KRT6C KRT16 KRT17",
        "Intestinal keratin set": "KRT6A KRT6B KRT7 KRT17 KRT23 KRT80",
        "Basal keratins": "KRT5 KRT14 KRT15 KRT19",
        "Differentiation": "KRT1 KRT10 FLG FLG2 LORICRIN IVL CASP14 DSC1 DSG1",
        "Envelope": "SPRR1A SPRR1B SPRR2A SPRR2D SPRR2E SPRR2F SPRR3",
        "Epidermal defense": "S100A7 S100A8 S100A9 PI3 DEFB4A LCN2 SERPINB3 SERPINB4",
        "Proliferation": "MKI67 TOP2A CDK1 UBE2C PCNA CENPF",
        "Lipid elongation": "ELOVL1 ELOVL3 ELOVL4 ELOVL6 FADS1 FADS2",
        "Ceramide synthesis": "CERS3 UGCG GBA ABCA12 PNPLA1 CYP4F22 ALOX12B ALOXE3",
        "Sebaceous lipids": "AWAT1 AWAT2 SCD FADS2 DGAT2 FAR2",
        "Junction proteins": "CLDN1 CLDN4 TJP1 OCLN CDH1 DSG1 DSC1",
        "Melanogenesis": "TYR TYRP1 DCT MLANA PMEL MITF",
        "Neutrophils": "FCGR3B S100A12 CSF3R CXCR1 CXCR2 FPR1",
        "Inflammatory RNA": "IL1B CXCL9 CXCL10 CCL20 CXCL1 CXCL8 IL6 IL22 IL17A CCL17 CCL22",
        "Type 17": "IL17A IL17F IL23R CCL20 IL22 IL26",
        "Type 2": "IL4 IL13 CCL17 CCL18 CCL22 CCL26 IL31",
        "T cell markers": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7",
        "Residency markers": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
        "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
        "Class II": "HLA-DRA HLA-DPA1 HLA-DPB1 HLA-DRB1 CD74 CIITA",
        "Macrophages": "C1QA C1QB C1QC CSF1R AIF1 TYROBP",
        "Endothelial junctions": "CLDN5 CDH5 ESAM PECAM1 JAM2",
        "Vascular adhesion": "SELE SELP VCAM1 ICAM1 MADCAM1",
        "Extracellular matrix": "COL1A1 COL1A2 COL3A1 COL6A1 COL6A2 DCN LUM",
        "Basement membrane": "COL4A1 COL4A2 COL7A1 COL17A1 LAMA3 LAMB3 LAMC2",
        "Wound matrix": "MMP1 MMP3 MMP9 MMP10 FN1 POSTN TNC",
    }
    return {"Atlas": a, "Skin": {k: g.split() for k, g in tissue.items()}}


def scores():
    x, meta = pd.read_pickle(Q / "skin.pkl")
    S = set.intersection(
        *[
            set(x[c].columns[(x[c].loc[meta[c].week == 0].std() > 0.05) & x[c].notna().all()])
            for c in maincodes
        ]
    )
    genes = sorted(S)
    a = []
    for group, v in sets().items():
        for k, g in v.items():
            g1 = [z for z in g if z in S]
            a.append(
                [
                    k + " program" if k in S else k,
                    group,
                    len(g),
                    len(g1),
                    "|".join(g1),
                    len(g1) >= max(3, 0.5 * len(g)),
                ]
            )
    sig = pd.DataFrame(a, columns="feature family proposed measured genes tested".split())
    save(sig, "membership")
    sig = sig[sig.tested].set_index("feature")
    terms = list(sig.index)
    assert sig.index.is_unique
    print(len(genes), sig.family.value_counts())
    data = {}
    ctx = []
    for c in maincodes:
        s = meta[c]
        y = x[c][genes]

        def z(y):
            b = y[s.week == 0]
            return (y - b.mean()) / b.std()

        v = z(y)
        a = z(pd.DataFrame({n: v[g.split("|")].mean(axis=1) for n, g in sig.genes.items()}))
        assert np.isfinite(a).all().all()
        full = a.join(v)
        for name, r in s.groupby(np.where(s.arm.eq("Placebo"), "Placebo", "Active")):
            if len(r) == 0:
                continue

            def grab(w, ref):
                m = r[r.week.eq(w) & r.ref.eq(ref)]
                return full.loc[m.index].set_axis(m.who)

            A, B, C, D0 = grab(0, 0), grab(0, 1), grab(weeks[c], 0), grab(weeks[c], 1)
            ids = A.index.intersection(B.index).intersection(C.index).intersection(D0.index)
            A, B, C, D0 = [h.loc[ids] for h in (A, B, C, D0)]
            pairs = {
                "Baseline": A - B,
                "Follow-up": C - D0,
                "Gap change": C - D0 - A + B,
                "Lesion change": C - A,
                "Reference change": D0 - B,
                "Vs baseline reference": C - B,
            }
            data[c, name] = pairs
            ctx.append(["GSE" + c, name, ",".join(r.arm.unique()), weeks[c], len(ids)])
            if c == "201827" and name == "Active":
                E, F = grab(52, 0), grab(52, 1)
                j = ids.intersection(E.index).intersection(F.index)
                assert len(j) == 27
                data[c, "Long"] = {n: t.loc[j] for n, t in pairs.items()}
                data[c, "Long"].update(
                    {
                        "Week 52": E.loc[j] - F.loc[j],
                        "Week 52 change": (E.loc[j] - F.loc[j]) - (A - B).loc[j],
                        "Late change": (E.loc[j] - F.loc[j]) - (C - D0).loc[j],
                    }
                )
    ctx = pd.DataFrame(ctx, columns="study arm exposure week people".split())
    save(ctx, "cohorts")
    print(ctx)
    pd.to_pickle((sig, terms, genes, data), Q / "pairs.pkl")
    return sig, terms, genes, data


def infer(t, cov=None):
    # Participant-weighted mean with fixed group composition and Welch degrees of freedom.
    n = sum(map(len, t))
    w = np.array([len(y) / n for y in t])
    m = np.array([y.mean() for y in t])
    v = np.array([y.var() / len(y) for y in t])
    b = w @ m
    u = v * w[:, None] ** 2
    c = u.sum(axis=0)
    df = (c**2) / np.where(c > 0, sum(a**2 / (len(y) - 1) for a, y in zip(u, t)), np.nan)
    p = 2 * st.t.sf(abs(b) / np.sqrt(np.where(c > 0, c, np.nan)), df)
    q = st.t.ppf(0.975, df) * np.sqrt(c)
    return pd.DataFrame(
        dict(feature=t[0].columns, people=n, studies=len(t), beta=b, lo=b - q, hi=b + q, p=p)
    )


def run():
    sig, terms, genes, data = scores()

    def test(t, other=None):
        if other is None:
            return infer(t)
        v = [len(y) / sum(map(len, t)) for y in t]
        # Same active-arm weights on each trial contrast. Variance is separate by study and arm.
        r = []
        for w, y, x in zip(v, t, other):
            for z, sgn in [(y, 1), (x, -1)]:
                r.append(z * (sgn * w * sum(map(len, t + other)) / len(z)))
        u = infer(r)
        u.studies = len(t)
        return u

    frames = []
    for name, cs in [("All", maincodes), ("AD", maincodes[1:])] + [
        ("GSE" + c, [c]) for c in maincodes
    ]:
        for arm in ["Active", "Placebo", "Difference"]:
            for endpoint in data[cs[0], "Active"]:
                ac = [data[c, "Active"][endpoint] for c in cs]
                pl = [data[c, "Placebo"][endpoint] for c in cs]
                out = test(ac if arm != "Placebo" else pl, pl if arm == "Difference" else None)
                out["scope"] = name
                out["arm"] = arm
                out["endpoint"] = endpoint
                frames.append(out)
    for ep, b in data["201827", "Long"].items():
        a = infer([b])
        a["scope"] = "52 weeks"
        a["arm"] = "Active"
        a["endpoint"] = ep
        frames.append(a)
    t = pd.concat(frames, ignore_index=True)
    t["family"] = t.feature.map(sig.family).fillna("Gene")
    t["q"] = t.groupby(["scope", "arm", "endpoint", "family"]).p.transform(
        lambda p: st.false_discovery_control(p.fillna(1))
    )
    t.to_pickle(Q / "complete.pkl")
    save(t[t.family != "Gene"], "programs")
    g = t.query('family=="Gene" and scope=="All" and arm=="Active" and endpoint=="Follow-up"')
    print(g.nsmallest(8, "p").round(5).to_string(index=False))
    z = t.query('family!="Gene" and scope=="All" and arm=="Active" and endpoint=="Follow-up"')
    print(z.nsmallest(20, "p").round(5).to_string(index=False))


if __name__ == "__main__":
    run()
