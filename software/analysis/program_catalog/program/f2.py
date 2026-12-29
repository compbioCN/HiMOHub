from art import *


def plot():
    f = Sheet("F2")
    p = f.panel
    t = df("pc_disease")
    m = t.query("q<.05").copy()
    a = p(
        (0, 0, 83, 62),
        "Recurrent effects, q < 0.05",
        "pc_disease",
        "Family membership was fixed before repeating gene voting without sources linked to the target disease. Each link passes a directional partial conjunction test for two diagnoses and two sources with BH q < 0.05 over 3,034 combinations. Edge width encodes negative log10 q. M5 and M6 denote C1QA+ macrophages and CDKN1C+ nonclassical monocytes. Labels show two representative genes per program. See the Program atlas for all 85 ranked signatures. PF014 also contains stromal markers.",
        (1, 8, 1, 2),
    )
    a.set(xlim=(0, 1), ylim=(0, 1))
    a.axis("off")
    left = ["PF004", "PF011", "PF016", "PF014"]
    right = ["B", "T", "MonoMac.05", "MonoMac", "MonoMac.06"]
    y1 = dict(zip(left, np.linspace(0.85, 0.15, 4)))
    y2 = dict(zip(right, np.linspace(0.91, 0.09, 5)))
    for row in m.itertuples():
        c = C4[row.program]
        y = y1[row.program]
        v = y2[row.cluster]
        a.add_patch(
            patches.PathPatch(
                path.Path([(0.467, y), (0.56, y), (0.61, v), (0.69, v)], [1, 4, 4, 4]),
                facecolor="none",
                edgecolor=c,
                lw=-np.log10(row.q) * 1.17,
                alpha=0.69,
            )
        )
    for k, n in zip(
        left,
        [
            "Interferon response\nIFI44L · IFI27",
            "S100 inflammatory\nresponse\nS100A12 · VCAN",
            "IL1R2-associated\nmyeloid response\nIL1R2 · ADAMTS2",
            "Complement and\nmatrix remodeling\nCOL1A2 · C1QB",
        ],
    ):
        a.scatter(0.467, y1[k], c=C4[k], lw=0.6, edgecolor="white", s=78, zorder=4)
        mark(a, 0.428, y1[k], n, "right", "center")
    for k, n in zip(right, ["B cells", "T cells", "M5 C1QA+", "MonoMac", "M6 CDKN1C+"]):
        a.scatter(0.69, y2[k], c=LINE[k.split(".")[0]], lw=0.6, edgecolor="white", s=72, zorder=4)
        mark(a, 0.725, y2[k], n, va="center")
    u = read("family_effects.tsv.gz").query('split=="disease"').merge(m[["program", "cluster"]])
    extract("recurrent", u)
    z = u.query('program=="PF004" and p in [@S,@C]').copy()
    z["group"] = z.p.map(nick)
    z["cat"] = z.cluster.map(cl)
    a = p(
        (83, 0, 46, 62),
        "IFN response",
        "recurrent",
        "PF004 in blood from systemic lupus erythematosus (SLE) and ileum from Crohn disease (CD 1). Estimated standardized differences versus study references with HC3 95% confidence intervals. M denotes monocytes and macrophages. In CD 1 the aggregate myeloid shift attenuates after matching on sex, age and depth (Fig. S4A).",
        (8, 14, 4, 11),
    )
    pair(a, z, ["SLE", "CD 1"], ["B", "T", "M", "M5"])
    key(a, ["SLE", "CD 1"], x=0.06, delta=0.47)
    z = u.query('cluster=="MonoMac" and p in [@S,@C,@D,@L]').copy()
    h = (
        z.pivot(index="program", columns="p", values="beta")
        .reindex(index=left, columns=[S, C, D, L])
        .rename(columns=nick)
    )
    a = f.heat(
        (129, 0, 54, 62),
        "Myeloid effects",
        "recurrent",
        "Disease-associated effect in SD units in the myeloid lineage. CD 1 and CD 2 share a source group. Sepsis and SLE were sampled in blood.",
        h,
        (-2, 2),
        pad=(14, 9, 11, 13),
    )
    borders(
        a,
        z.pivot(index="program", columns="p", values="q").reindex(index=left, columns=[S, C, D, L]),
    )
    f.md[-1]["legend"] += " Outlined squares have BH q < 0.05."
    z = df("donors")
    for i, (k, name) in enumerate([("T", "T cells"), ("B", "B cells"), ("MonoMac", "MonoMac")]):
        a = p(
            (45 * i, 62, 45, 58),
            name + " in CD",
            "donors",
            "Donor values of the complete IFN response in "
            + name
            + " from the CD 1 ileum. Blue denotes the study reference and red denotes disease. Lines give medians. Values are means of log2(1 + CPM).",
            (12, 13, 3, 8),
        )
        h = z[(z.p == C) & (z.cluster == k)]
        dots(a, [h[h.dx == x].PF004 for x in ["Ref", "02.01"]], "IFI44L score", ["Ref", "CD"])
        note(a, f)
    a = p(
        (135, 62, 48, 58),
        "T cell ETV7",
        "singles.tsv.gz",
        "ETV7 in T cells. Standardized effects with HC3 95% intervals from models with log depth and cell count. The targeted gene screen included 1,619 eligible gene and identity combinations across five immune populations.",
        (12, 13, 4, 12),
    )
    s = dat("singles.tsv.gz")
    v = (
        s[(s.cluster == "T") & (s.program == "ETV7") & (s.p.isin([C, D, S, L]))]
        .set_index("p")
        .loc[[S, C, D, L]]
    )
    forest(a, v, [nick(k) for k in v.index], cs=[BLUE, RED, RED, PURPLE])
    v = (
        s[s.cluster == "MonoMac.06"]
        .pivot(index="program", columns="p", values="beta")
        .dropna(subset=[S, L])
    )
    a = p(
        (0, 120, 49, 64),
        "M6, q < 0.05",
        "singles.tsv.gz",
        "Standardized gene effects in the CDKN1C+ M6 cluster of nonclassical monocytes. Highlighted genes pass the directional cross-disease test at BH q < 0.05. Points are genes tested in both SLE and sepsis.",
        (12, 10, 4, 12),
    )
    g = df("gene_pc").query('cluster=="MonoMac.06" and q<.05').program.tolist()
    a.axhline(0, c="#b6babb", lw=0.55)
    zero(a)
    a.scatter(v[S], v[L], c="#9ebcd5", s=6, alpha=0.7, lw=0)
    a.scatter(v.loc[g, S], v.loc[g, L], c=RED, s=15, lw=0.3, edgecolors="white")
    a.set(xlabel="SLE (SD)", ylabel="Sepsis (SD)")
    ticks(a)
    for j, k in enumerate(["C1QB", "C1QC", "S100A8"]):
        a.annotate(
            k,
            (v.loc[k, S], v.loc[k, L]),
            xytext=(0.04, 0.94 - j * 0.115),
            textcoords="axes fraction",
            arrowprops=dict(arrowstyle="-", lw=0.55, color="black"),
            va="top",
        )
    a = p(
        (49, 120, 52, 64),
        "M6 gene effects",
        "singles.tsv.gz",
        "Five M6 genes pass the same-direction screen. Blue and red show adjusted contrasts with HC3 95% intervals. The SLE and sepsis models include 258 and 29 donors, respectively.",
        (15, 14, 4, 11),
    )
    h = s[(s.program.isin(g)) & (s.cluster == "MonoMac.06")].copy()
    h["cat"] = h.program
    h["group"] = h.p.map(nick)
    pair(a, h, ["SLE", "Sepsis"], g)
    key(a, ["SLE", "Sepsis"], x=0, delta=0.45)
    for i, (k, lab) in enumerate([(S, "SLE"), (L, "Sepsis")]):
        a = p(
            (101 + 41 * i, 120, 41, 64),
            lab + " M6",
            "donors",
            "Mean log2(1 + CPM) over C1QA, C1QB and C1QC in M6 cells by donor. These genes are members of the mixed COL1A2 family. Lines give medians.",
            (14, 13, 3, 8),
        )
        v = z[(z.cluster == "MonoMac.06") & (z.p == k)]
        dots(a, [v[v.dx == "Ref"].C1Q, v[v.dx != "Ref"].C1Q], "C1Q score", ["Ref", lab])
        note(a, f)
    q = extract(
        "goblet",
        read("epithelial.tsv").query(
            'cluster=="Epithelial.10" and adj=="Markers" and contrast=="CD" and score in ["All","DUOX"]'
        ),
    )
    q["group"] = q.score
    q["cat"] = q.p.map(nick)
    a = p(
        (0, 184, 56, 63),
        "MUC2+ goblet cells",
        "goblet",
        "PF030 and DUOX effects in ileal goblet cells. Models include depth, cell count and identity markers. CD 3 is a second source group with five cases and 21 references. Its DUOX interval includes zero. Bars are HC3 95% intervals.",
        (10, 14, 4, 12),
    )
    pair(a, q, ["All", "DUOX"], ["CD 1", "CD 2", "CD 3"])
    key(a, ["PF030", "DUOX"], x=0.09, delta=0.46)
    q = extract(
        "goblet_donors",
        read("epithelial_scores.tsv.gz").query('cluster=="Epithelial.10" and contrast=="CD"'),
    )
    for i, k in enumerate([C, D]):
        a = p(
            (56 + 42 * i, 184, 42, 63),
            nick(k) + " ileum",
            "goblet_donors",
            "Paired PF030 and DUOX program scores per donor. Blue and red show study references and Crohn disease. Both scores are measured within MUC2+ cells.",
            (10, 14, 3, 12),
        )
        h = q[q.p == k]
        scatter(a, h.All, h.DUOX, h.dx != "Ref", "PF030", "DUOX", size=7)
        note(a, f, True)
    h = extract("goblet_genes", read("epithelial_genes.tsv").query('cluster=="Epithelial.10"'))
    g = ["FOXD1", "CLDN8", "KHDRBS2", "GUCA2B", "CUBN", "RFLNB", "TFEC", "APOA1"]
    qq = (
        h[h.feature.isin(g) & h.p.isin([C, D, Q])]
        .pivot(index="feature", columns="p", values="q")
        .reindex(index=g, columns=[C, D, Q])
    )
    h = (
        h[h.feature.isin(g) & h.p.isin([C, D, Q])]
        .pivot(index="feature", columns="p", values="beta")
        .reindex(index=g, columns=[C, D, Q])
        .rename(columns=nick)
    )
    a = f.heat(
        (140, 184, 43, 63),
        "PF030 q < 0.05",
        "goblet_genes",
        "Selected PF030 members in MUC2+ cells, in SD units. Blank entries indicate that a model could not be estimated. The complete family score combines 19 genes.",
        h,
        (-2, 2),
        pad=(18, 8, 10, 11),
    )
    borders(a, qq)
    f.md[-1]["legend"] += " Outlined squares have BH q < 0.05."
    f.save()


if __name__ == "__main__":
    plot()
