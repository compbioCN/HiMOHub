from art import *


def plot():
    f = Sheet("S4")
    p = f.panel
    m = df("matched")
    r = df("matching")

    def paired(box, q, title, lab, desc):
        a = p(
            box,
            title,
            "matching",
            desc
            + " Lines join different donors matched without replacement within one study on sex, age within ten years, cell count and mapped counts within twofold. Red denotes cases and the black line connects group means. Values are means of log2(1 + CPM).",
            (13, 13, 3, 8),
        )
        teststrip(a, st.ttest_rel(q.case, q.ref).pvalue)
        a.plot(
            [0, 1],
            q[["ref", "case"]].to_numpy().T,
            lw=0.45 if len(q) > 20 else 0.75,
            c="#89a6b6",
            alpha=0.49 if len(q) > 20 else 0.75,
        )
        for j, k in enumerate(["ref", "case"]):
            a.scatter(
                j + rng.uniform(-0.045, 0.045, len(q)),
                q[k],
                c=[BLUE, RED][j],
                s=7 if len(q) > 20 else 14,
                alpha=0.8,
                lw=0,
                zorder=4,
            )
        a.plot([0, 1], [q.ref.mean(), q.case.mean()], lw=1.4, c="black", zorder=6)
        a.set(xticks=[0, 1], xticklabels=["Ref", "Case"], xlim=(-0.2, 1.2), ylabel=lab)
        ticks(a, None, 4)

    a = p(
        (0, 0, 55, 61),
        "Matched IFN",
        "matched",
        "Whole-family PF004 contrasts after matching within SLE blood and CD 1 ileum. Effects divide the pair mean difference by the eligible pooled SD before matching. Intervals are paired t 95% intervals. M5 marks C1QA+ macrophages. All 378 tests are retained in the matching table.",
        (10, 14, 4, 12),
    )
    u = m.query('program=="PF004" and p in [@C,@S]').copy()
    u["cat"] = u.cluster.map(cl).fillna(u.cluster)
    u["group"] = u.p.map(nick)
    pair(a, u, ["SLE", "CD 1"], ["B", "T", "M", "M5"])
    key(a, ["SLE", "CD 1"], x=0.02, delta=0.49)
    for j, (k, c, title) in enumerate(
        [(S, "B", "Lupus B"), (C, "B", "CD 1 B"), (D, "B", "CD 2 B")]
    ):
        b = r[(r.p == k) & (r.cluster == c) & (r.program == "PF004")]
        paired(
            (55 + j * 42.6, 0, 42.6, 61),
            b,
            title,
            "IFI44L score",
            "Matched IFI44L family scores in B cells, " + str(len(b)) + " pairs.",
        )
    a = p(
        (0, 61, 55, 62),
        "CDKN1C+ cells",
        "matched",
        "M6 nonclassical monocyte family effects in 96 lupus and nine sepsis pairs. The C1Q score combines C1QA, C1QB and C1QC. All four case increases are significant after BH correction in both studies. Bars are paired t 95% intervals.",
        (15, 14, 4, 12),
    )
    u = m.query('cluster=="MonoMac.06" and p in [@S,@L]').copy()
    u["cat"] = u.program
    u["group"] = u.p.map(nick)
    pair(a, u, ["SLE", "Sepsis"], ["PF011", "PF014", "PF016", "C1Q"])
    key(a, ["SLE", "Sepsis"], x=0.03, delta=0.46)
    for j, k in enumerate([S, L]):
        paired(
            (55 + j * 42.5, 61, 42.5, 62),
            r[(r.p == k) & (r.cluster == "MonoMac.06") & (r.program == "C1Q")],
            nick(k) + " M6",
            "C1Q score",
            "Matched complement scores in CDKN1C+ M6 cells.",
        )
    a = p(
        (140, 61, 43, 62),
        "M6 C1Q",
        "matched",
        "C1Q contrasts across all matched blood models in M6. The RA interval spans zero, so a shared rise across all rheumatic diagnoses is unproven. Bars show paired t 95% intervals.",
        (12, 13, 4, 12),
    )
    u = m.query('cluster=="MonoMac.06" and program=="C1Q"').sort_values("beta")
    forest(a, u, u.p.map(nick), cs=[TEAL, BLUE, RED])
    a = p(
        (0, 123, 55, 62),
        "Goblet cells",
        "matched",
        "Matched MUC2+ cells in CD 1 and CD 2. Cases compared with matched reference donors showed higher DUOX and IFN and lower PF030 in both datasets. The two datasets share a source. Bars show paired t 95% intervals.",
        (14, 14, 4, 12),
    )
    u = m.query('cluster=="Epithelial.10" and p in [@C,@D]').copy()
    u["cat"] = u.program.replace({"E_DUOX": "DUOX"})
    u["group"] = u.p.map(nick)
    pair(a, u, ["CD 1", "CD 2"], ["PF004", "PF030", "DUOX"])
    key(a, ["CD 1", "CD 2"], x=0.03, delta=0.5)
    for j, k in enumerate([C, D]):
        a = p(
            (55 + j * 42.5, 123, 42.5, 62),
            nick(k) + " shifts",
            "matching",
            "Each point is a matched case and reference pair in the MUC2+ subset. Values show the within-pair difference in units of the pooled SD. The marked quadrant corresponds to PF030 loss and DUOX increase.",
            (11, 13, 3, 12),
        )
        b = r[(r.p == k) & (r.cluster == "Epithelial.10")].pivot(
            index="pair", columns="program", values="effect"
        )
        ax = b.PF030
        ay = b.E_DUOX
        zero(a)
        a.axhline(0, ls=":", lw=0.8, c="#7c878a")
        scatter(a, ax, ay, (ax < 0) & (ay > 0), "PF030 (SD)", "DUOX (SD)", size=11)
        note(a, f, True)
    a = p(
        (140, 123, 43, 62),
        "Microglia",
        "matched",
        "Microglial lipid contrasts in Alzheimer disease (AD), Parkinson disease (PD) and atherosclerotic cardiovascular disease (ASCVD) cortex. AD and PD draw on the same source. Error bars give paired t 95% intervals.",
        (14, 13, 4, 12),
    )
    u = m.query('program=="lipid" and cluster=="Microglia"').sort_values("dx")
    forest(a, u, ["AD", "PD", "ASCVD"], "Lipid (SD)", [RED, BLUE, TEAL])
    paired(
        (0, 185, 42, 62),
        r.query('program=="lipid" and cluster=="Microglia" and dx=="04.03"'),
        "AD cortex",
        "Lipid score",
        "Microglial lipid scores for 196 case and reference pairs, q = 5.1 × 10−12.",
    )
    s = extract("brain", read("brain.tsv"))
    u = (
        s.query('dx=="04.03" and age==0 and covars=="primary"')
        .pivot(index="score", columns="cluster", values="beta")
        .reindex(
            index=[
                "Glial_lipid",
                "Glial_IFN",
                "Homeostasis",
                "Astro_reactive",
                "Vascular",
                "Barrier",
                "Glial_complement",
                "A_SOCS",
                "G_CCL3",
            ],
            columns=["Microglia", "Oligodendrocyte", "Astrocyte", "OPC", "Mural"],
        )
    )
    qq = (
        s.query('dx=="04.03" and age==0 and covars=="primary"')
        .pivot(index="score", columns="cluster", values="q")
        .reindex(index=u.index, columns=u.columns)
    )
    u.index = [
        "Lipid",
        "IFN",
        "Resting",
        "Reactive",
        "Vascular",
        "Barrier",
        "C1Q / C3",
        "SOCS",
        "CCL3",
    ]
    a = f.heat(
        (42, 185, 54, 62),
        "AD glia, q < 0.05",
        "brain",
        "AD cortical program effects in SD units from a joint disease model with age and sex. MG, Oligo, Astro and OPC indicate microglia, oligodendrocytes, astrocytes and oligodendrocyte precursors. The full matrix includes imprecise estimates.",
        u.rename(columns=cl),
        (-0.7, 0.7),
        pad=(16, 9, 12, 13),
    )
    borders(a, qq)
    f.md[-1]["legend"] += " Outlined squares have BH q < 0.05."
    u = extract("lipid", read("lipid.tsv"))
    a = p(
        (96, 185, 50, 62),
        "Lipid genes",
        "lipid",
        "Top eight positive gene estimates in microglia after adjustment for age, sex, PD, number of nuclei and mapped counts. Bars show HC3 95% intervals. Full gene estimates are available for all five lineages.",
        (15, 13, 4, 12),
    )
    h = u[
        (u["class"] == "gene") & (u.lineage == "Microglia") & (u.age == 0) & (u.gene != "All")
    ].nlargest(8, "beta")
    forest(a, h, h.gene, cs=[RED if k < 0.05 else BLUE for k in h.q])
    a = p(
        (146, 185, 37, 62),
        "AD lipids",
        "brain",
        "Microglial lipid score after depth adjustment in the full AD model and in donors aged at least 70 or 80 years. The groups overlap. Intervals are HC3 95% intervals.",
        (10, 13, 3, 12),
    )
    h = s.query(
        'cluster=="Microglia" and score=="Glial_lipid" and dx=="04.03" and covars=="depth"'
    ).sort_values("age")
    forest(a, h, ["All", "70+", "80+"], "SD", [RED, BLUE, TEAL])
    f.save()


if __name__ == "__main__":
    plot()
