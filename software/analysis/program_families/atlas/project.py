from exclusions import block_sets
from lib import *
from families import consensus
from multiprocessing import get_context
from itertools import combinations

families = df("families.tsv")
families = families[(families.blocks >= 3) & ~families.sex_flag]
mem = df("membership.tsv")
mem = mem[mem.family.isin(families.family)]
old = {r.key: r.genes.split("|") for r in df(prev / "sets.tsv")[:10].itertuples()}
manual = {
    "Glial_lipid": "APOE LPL GPNMB TREM2 LIPA CTSB NPC2 ABCA1 CD9 CST7 SOAT1 PLIN2 SPP1 LGALS3",
    "Glial_IFN": "ISG15 IFIT1 IFIT3 STAT1 IRF7 MX1 OAS1 OAS2 IFI44L IFITM3 GBP1 CXCL10",
    "Homeostasis": "P2RY12 TMEM119 SALL1 HEXB GPR34 CX3CR1 CSF1R OLFML3",
    "Astro_reactive": "GFAP VIM CD44 SERPINA3 C3 CHI3L1 TIMP1 CLU MAOB CRYAB",
    "Vascular": "VCAM1 ICAM1 SELE SELP ACKR1 CXCL10 CXCL9 CCL2 CX3CL1 ENG EDN1",
    "Barrier": "CLDN5 OCLN JAM2 TJP1 SLC2A1 ABCB1 MFSD2A ABCG2 SLC7A5 SLC16A1",
    "Fib_matrix": "COL1A1 COL1A2 COL3A1 COL5A1 POSTN LUM DCN SPARC FN1 COL6A1 COL6A2",
    "Stroma_chem": "CCL2 CCL7 CCL19 CXCL1 CXCL2 CXCL3 CXCL8 CXCL10 CXCL12 IL6 PTGS2",
    "B_activation": "CD69 CD83 CD86 CD40 FOS JUNB EGR1 EGR2 NR4A1 NFKBIA CD79A",
    "Plasma_secretory": "MZB1 XBP1 PRDM1 JCHAIN DERL3 SEC11C FKBP11 PDIA4 HSPA5 SSR4",
    "Myeloid_chem": "CXCL8 CCL3 CCL4 IL1B TNF CXCL2 NFKBIA EGR1 IL1A IL6 PTGS2",
    "T_effector": "NKG7 GZMB GZMK CCL5 PRF1 GNLY CTSW FGFBP2 GZMH CST7",
    "T_exhaustion": "PDCD1 CTLA4 TIGIT HAVCR2 TOX LAG3 CXCL13 BATF ENTPD1",
    "Glial_complement": "C1QA C1QB C1QC C3 C3AR1 C5AR1 CFB CLU SERPING1 C4A C4B",
}
fixed = {**old, **{k: v.split() for k, v in manual.items()}}


def sets_exclude(blocks):
    y = mem[~mem.block.isin(blocks)]
    gs = {}
    for k, v in y.groupby("family"):
        if v.block.nunique() < 2:
            continue
        g = consensus(v)
        if len(g) >= 6:
            gs[k] = g
    return gs


def calc(X, G, t, gs):
    keys = []
    rows = []
    cov = []
    ids = pd.Index(G)
    for k, v in gs.items():
        j = ids.get_indexer(v)
        j = j[j >= 0]
        if len(j) < 0.8 * len(v):
            continue
        keys.append(k)
        rows.append(j)
        cov.append(len(j))
    if not len(keys):
        return pd.DataFrame(index=t.index)
    S = sp.csr_matrix(
        (
            np.repeat(1 / np.array(cov), cov),
            (np.repeat(np.arange(len(cov)), cov), np.concatenate(rows)),
        ),
        shape=(len(keys), len(G)),
    )
    Y = sp.diags(1e6 / (t.depth.to_numpy() + 1)) @ X[t.id.to_numpy()]
    Y.data = np.log2(1 + Y.data)
    return pd.DataFrame((Y @ S.T).toarray(), columns=keys, index=t.index)


def byproject(p):
    y = x[x.p == p].copy().reset_index(drop=True)
    X, G = get(p)
    block = y.block.iloc[0]
    u = calc(X, G, y, fixed)
    ma = y[
        [
            "sid",
            "p",
            "cluster",
            "lineage",
            "dx",
            "dn",
            "depth",
            "id",
            "block",
            "n",
            "modality",
            "tissue",
        ]
    ].join(u)
    fit = []
    raw = []
    for dx in gg(y):
        if (y.dx == dx).sum() < 5:
            continue
        tests = [("source", ss[block]), ("disease", dd[dx]), ("fixed", fixed)]
        for fold, gs in tests:
            score = u if fold == "fixed" else calc(X, G, y, gs)
            for c, v in y.groupby("cluster"):
                spec = prep(v, dx)
                if spec is None:
                    continue
                b, D, _ = spec
                A = score.loc[v.index[v.dx.isin(["Ref", dx])]].values
                ok = A.std(0) > 1e-4
                names = score.columns[ok]
                if not len(names):
                    continue
                B = A[:, ok]
                Z = (B - B.mean(0)) / B.std(0)
                e, l, h, pval = linear(D, Z)
                for k, r, lo, hi, pv in zip(names, e, l, h, pval):
                    fit.append(
                        [
                            p,
                            block,
                            c,
                            dx,
                            fold,
                            k,
                            len(b),
                            int(D.case.sum()),
                            int(len(b) - D.case.sum()),
                            r,
                            lo,
                            hi,
                            pv,
                        ]
                    )
        for c in ["Microglia", "Astrocyte", "Endothelial", "Mural", "OPC", "Oligodendrocyte"]:
            if p != "37a17b_cortex" or dx not in ["04.03", "04.04"]:
                continue
            v = y[(y.cluster == c) & (y.dx.isin(["Ref", "04.03", "04.04"]))]
            for ag in [0, 70, 80]:
                b = v[(v.age_num >= ag) & v.sex.isin(["male", "female"])]
                if min(b.dx.eq("Ref").sum(), b.dx.eq("04.03").sum(), b.dx.eq("04.04").sum()) < 5:
                    continue
                names = list(manual)[:6] + ["Glial_complement", "A_SOCS", "G_CCL3"]
                N = [k for k in names if k in u and u.loc[b.index, k].std() > 1e-4]
                B = u.loc[b.index, N].values
                Z = (B - B.mean(0)) / B.std(0)
                w = (b.age_num - b.age_num.mean()) / 10
                for adj in ["primary", "depth"]:
                    D = np.column_stack(
                        [
                            np.ones(len(b)),
                            b.dx.eq(dx),
                            b.dx.eq("04.03" if dx == "04.04" else "04.04"),
                            b.sex.eq("male"),
                            w,
                            w * w,
                        ]
                    )
                    if adj == "depth":
                        D = np.column_stack([D, np.log(b.depth), np.log(b.dn)])
                    for k, ep, lo, hi, pv in zip(N, *linear(D, Z)):
                        raw.append(
                            [
                                c,
                                dx,
                                k,
                                ag,
                                adj,
                                len(b),
                                b.dx.eq(dx).sum(),
                                b.dx.eq("Ref").sum(),
                                ep,
                                lo,
                                hi,
                                pv,
                            ]
                        )
    return ma, fit, raw


def get(p):
    return mat(p)


if __name__ == "__main__":
    x = eligible(selected()).copy()
    ss = {k: sets_exclude({k}) for k in x.block.unique()}
    block_dx = block_sets()
    dd = {k: sets_exclude(set(x[x.dx == k].block) | block_dx.get(k, set())) for k in gg(x)}
    write(
        pd.DataFrame(
            [
                (lab, q, k, "|".join(g))
                for lab, l in [("source", ss), ("disease", dd), ("fixed", {"all": fixed})]
                for q, gs in l.items()
                for k, g in gs.items()
            ],
            columns="split excluded program genes".split(),
        ),
        "fold_genes.tsv",
    )
    with get_context("fork").Pool(14) as pool:
        r = pool.map(byproject, sorted(x.p.unique()), chunksize=1)
    write(pd.concat([v[0] for v in r], ignore_index=True), "fixed_scores.tsv.gz")
    q = pd.DataFrame(
        sum([v[1] for v in r], []),
        columns="p block cluster dx split program n case ref beta lo hi pval".split(),
    )
    q["q"] = q.groupby("split").pval.transform(lambda u: fdr(u.values))
    write(q, "family_effects.tsv.gz")
    c = pd.DataFrame(
        sum([v[2] for v in r], []),
        columns="cluster dx score age covars n case ref beta lo hi pval".split(),
    )
    c["q"] = c.groupby(["age", "covars"]).pval.transform(lambda u: fdr(u.values))
    write(c, "brain.tsv")
    print(q.groupby("split").size())
    print(
        c[(c.age == 0) & (c.covars == "primary")].nsmallest(8, "q")[
            ["cluster", "dx", "score", "beta", "q"]
        ]
    )
