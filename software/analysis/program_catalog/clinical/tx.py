from style import *

series = ["GSE178228_Ixekizumab_28", "GSE201827_Secukinumab_84", "GSE268958_Brodalumab_84"]
studies = ["Ixe", "Sec", "Bro"]
drugs = ["Ixekizumab", "Secukinumab", "Brodalumab"]
armcols = [TEAL, RED, PURPLE]
placebo = "GSE201827_Placebo_84"
paired = " Study endpoints are week 4 on ixekizumab (Ixe, 27 people, GSE178228), week 12 on secukinumab (Sec, 33 people, GSE201827) and week 12 on brodalumab (Bro, 33 people, GSE268958)."
patients = " GSE201827 included 33 secukinumab and 22 placebo participants with both sites at baseline and week 12."
labels = " Each score averages within-sample gene percentile ranks. The plotted gene identifies a whole atlas family."
sel = grab("reversal").query("direction_q<.05").sort_values("direction_q")
ordr = ["PF006", "PF004", "PF001", "PF011", "PF009", "PF026", "PF048", "PF043"]
assert set(ordr) == set(sel.program)
raw = grab("skin_scores")
stats = grab("skin_all")
adj = grab("skin_control")
sk = get("skin").query("program=='SK1' and group in ['Sec12','Pla12']")
long = rd("long_skin")


def d1(p, box, k):
    nm = names[k]
    q = sel.query("program==@k").iloc[0]
    a = add(
        p,
        box,
        (nm + " family" if k != "PF048" else "PF048 program"),
        "skin_scores",
        f"{k} paired lesional score changes. Dots are participant-level changes. Symbols in black show mean and 95% t interval. Joint reversal q = {q.direction_q:.4g}."
        + (
            " PF048 denotes the full lymphatic-associated score. PDPN alone moved in the opposite direction on average."
            if k == "PF048"
            else ""
        )
        + paired
        + labels,
        (13, 8, 2.4, 7.4),
    )
    hzero(a)
    for j, s in enumerate(series):
        t = raw.query("series==@s and program==@k").dL
        a.scatter(
            j + rng.normal(0, 0.106, len(t)),
            t,
            c=armcols[j],
            s=8.5,
            ec="white",
            lw=0.26,
            alpha=0.77,
        )
        interval(a, j, mean_ci(t), "black", hor=False)
    a.set_xticks(range(3), studies)
    a.set(xlim=(-0.47, 2.47), ylabel="Δ lesion rank")
    topnote(a, pnum(q.direction_q, "q"))


def regimes(p, box, k):
    a = add(
        p,
        box,
        names[k] + " in NL",
        "skin_scores",
        f"Nonlesional (NL) changes at week 12 for {k}. The difference in changes is tested using Welch intervals with BH correction over 60 contrast and family combinations. Dots are participants. Black bars show medians."
        + patients,
        (13, 8, 3, 7.5),
    )
    hzero(a)
    for j, s in enumerate([series[1], placebo]):
        violin(a, j, raw.query("program==@k and series==@s").dN, [RED, BLUE][j])
    a.set_xticks([0, 1], ["Sec", "Plac."])
    a.set_ylabel("Δ NL rank")
    a.set_ylim(top=a.get_ylim()[1] + 0.25 * np.ptp(a.get_ylim()))
    qmark(a, adj.query("program==@k and contrast=='dN'").q.iloc[0])


def S1(p, r, typ):
    a = add(
        p,
        r,
        "Lesional skin" if typ == "L" else "Nonlesional skin",
        "skin",
        "SK1 mean rank for 30 genes from two other skin cohorts. Each line joins baseline and week 12 in one participant. Dark lines give arm means with 95% t intervals."
        + patients,
        (11, 8, 2.5, 10.7),
    )
    for j, (group, c) in enumerate([("Sec12", RED), ("Pla12", BLUE)]):
        z = sk[sk.group == group][[typ + "0", typ + "t"]].values.T
        xpos = [2 * j, 2 * j + 1]
        a.plot(xpos, z, c=c, lw=0.65, alpha=0.38)
        a.plot(xpos, z.mean(1), c="black")
        for xi, m in zip(xpos, z):
            interval(a, xi, mean_ci(m), "black", False)
    a.set(xlim=(-0.28, 3.28), ylim=(47, 96), ylabel="SK1 rank")
    a.set_xticks([0, 1, 2, 3], ["0", "12"] * 2)
    a.set_xlabel("Sec         Placebo")
    contrast = "d" + typ
    z = get("interaction").query('program=="SK1" and measure==@contrast').iloc[0]
    topnote(a, pnum(z.q, "q"), 0.23)
    p.legs[-1][-1] += (
        " Label gives the BH-corrected Welch test of between-arm differences in changes."
    )


def spread(p, r, what):
    y = add(
        p,
        r,
        "Drug vs placebo" if what == "dL" else "Site contrast",
        "skin_control",
        (
            "Secukinumab minus placebo for lesional changes."
            if what == "dL"
            else "Difference of changes in lesions minus changes in nonlesional sites, comparing secukinumab with placebo."
        )
        + " Horizontal bars show Welch 95% intervals for the eight families that reverse across studies. Colored dots meet BH q < 0.05 and open dots indicate other estimates."
        + patients,
        (18, 8, 2.4, 11),
    )
    pin(y, keys(ordr))
    vzero(y)
    for i, k in enumerate(ordr):
        w = adj.query("program==@k and contrast==@what").iloc[0]
        c = RED if w.effect > 0 else BLUE
        y.hlines(i, w.lo, w.hi, colors=c, lw=1)
        y.plot(w.effect, i, "o", ms=3.7, mec=c, mew=0.8, mfc=c if w.q < 0.05 else "white")
    y.set(xlabel="Δ rank" if what == "dL" else "Δ L − Δ NL")
    topnote(y, "Filled q<0.05", 0.15)


def F7():
    p = Page("F7", height=247)
    r = panelrow(0, 55, [64, 62, 57])
    a = add(
        p,
        r[0],
        "Reversals, q<0.05",
        "reversal",
        "Eight of the 14 atlas families with at least 80% coverage on every platform showed consistent reversal. First two columns give lesional minus nonlesional ranks at baseline for Sec and Bro. Next three give lesion changes. Direction must agree within baseline and change panels and reverse between them. The joint test uses the largest of five paired two-sided P values for consistent signs, otherwise one, with BH correction."
        + paired
        + labels,
        (18, 8, 11, 9),
    )
    hm(
        p,
        a,
        sel.set_index("program").loc[
            ordr,
            ["Sec_gap", "Bro_gap", "effect_Ixekizumab", "effect_Secukinumab", "effect_Brodalumab"],
        ],
        ["Sec", "Bro", "Ixe", "Sec", "Bro"],
        keys(ordr),
        [-24, 24],
    )
    a.axvline(1.5, lw=2.8, c="black")
    a.set_xlabel("L − NL     Δ lesion")
    a = add(
        p,
        r[1],
        "Atlas cell states",
        "localization",
        "Mean cell scores across named clusters of the full human atlas. The matrix shows the top cluster for each reversing family. M denotes monocytes and macrophages, Neu neutrophils, E epithelial cells and Endo endothelium. PF048 peaks in CCL21+ lymphatic endothelium (LEC) and PF043 in DCD+ sweat glands. Treatment scores are measured in whole tissue and cannot identify which cell changed.",
        (17.8, 8, 10, 15.6),
    )
    v = grab("localization").set_index("cluster")[ordr]
    cols = list(dict.fromkeys(v.idxmax().tolist()))
    short = {
        "Endothelial": "Endo",
        "MonoMac": "M",
        "Neutrophil": "Neu",
        "Epithelial": "E",
        "Fibroblast": "Fib",
    }

    def abr(i):
        return short.get(i.split(".")[0], i.split(".")[0]) + i.split(".")[-1]

    hm(
        p,
        a,
        v.loc[cols].T,
        [abr(t) for t in cols],
        keys(ordr),
        [0, 1.6],
        angle=55,
        cmap=LinearSegmentedColormap.from_list("warm", ["#FAF8EF", GOLD, RED, "#881E39"]),
    )
    a = add(
        p,
        r[2],
        "Residual CD3D family",
        "skin_scores",
        "The CD3D-associated family PF009 decreases after treatment. At week 12, lesions remain above each individual’s baseline nonlesional score in the group mean on secukinumab (+3.95) and brodalumab (+2.23). Joint BH q = 0.031 across 14 families. Dots are participants. Black bars show medians. Brodalumab lacked concurrent nonlesional sampling.",
        (12, 8, 3, 7.5),
    )
    hzero(a)
    for j, s in enumerate(series[1:]):
        violin(a, j, raw.query("series==@s and program=='PF009'").vs_base, armcols[1 + j])
    a.set_xticks([0, 1], ["Sec", "Bro"])
    a.set_ylabel("L12 − initial NL")
    a.set_ylim(top=a.get_ylim()[1] + 0.26 * np.ptp(a.get_ylim()))
    qmark(a, grab("reference_persistence").query("program=='PF009'").q.iloc[0])
    r = panelrow(55, 44, [45, 46, 46, 46])
    for bb, k in zip(r, ["PF006", "PF011", "PF048", "PF043"]):
        d1(p, bb, k)
    r = panelrow(99, 53, [52, 51, 40, 40])
    spread(p, r[0], "dL")
    spread(p, r[1], "dL-dN")
    regimes(p, r[2], "PF006")
    regimes(p, r[3], "PF011")
    r = panelrow(152, 46, [44, 44, 48, 47])
    S1(p, r[0], "L")
    S1(p, r[1], "N")
    a = add(
        p,
        r[2],
        "SK1 response",
        "interaction",
        "Drug minus placebo for changes in SK1 ranks within each site and for the lesion by site interaction. Differences are −23.80 in lesions, −12.53 at nonlesional sites and −11.27 between sites. Lines show Welch 95% intervals."
        + patients,
        (14, 8, 3, 11),
    )
    vzero(a)
    pin(a, ["L", "NL", "L − NL"])
    for i, k in enumerate(["dL", "dN", "interaction"]):
        h = get("interaction").query("program=='SK1' and measure==@k").iloc[0]
        interval(a, i, h[["delta", "lo", "hi"]], [RED, TEAL, PURPLE][i])
    a.set(xlabel="Drug − placebo")
    topnote(a, "q<0.001", 0.24)
    a = add(
        p,
        r[3],
        "Two references",
        "skin",
        "Week 12 lesion rank relative to baseline NL and to same-day NL. Participants in the colored quadrant are at or below baseline NL and above concurrent NL. These are 20 secukinumab recipients and no placebo recipients. Two-sided Fisher BH q = 0.000171. This comparison describes relative rank."
        + patients,
        (12, 8, 3, 11),
    )
    hzero(a)
    vzero(a)
    a.fill_between([-36, 0], 0, 45, color=GOLD, alpha=0.23, lw=0)
    for j, g in enumerate(["Sec12", "Pla12"]):
        m = sk[sk.group == g]
        a.scatter(m.vs_base, m.gap, c=[RED, BLUE][j], s=11, edgecolor="white", lw=0.2)
    a.set(xlim=(-30, 43), ylim=(-16, 53), xlabel="L − initial NL", ylabel="L − current NL")
    a.set_xticks([-30, 0, 30])
    key(a, ["Sec", "Plac."], [RED, BLUE], loc="upper left", n=2)
    mark(a, "q<0.001", (0.96, 0.06), va="bottom", align="right")
    r = panelrow(198, 49, [73, 54, 56])
    a = add(
        p,
        r[0],
        "Paired SK1 trajectories",
        "long_skin",
        "SK1 ranks in 27 people on secukinumab with six biopsies each. Columns are individuals ordered by reference switch status at both visits, then weeks 12 or 52 only, then neither. Each row is one site and time point. Week 52 has no parallel placebo group.",
        (12.5, 8, 10.7, 3),
    )
    g = long.sort_values(["switch12", "switch52", "current12"], ascending=False)
    v = g[["L0", "L12", "L52", "N0", "N12", "N52"]].to_numpy().T
    hm(
        p,
        a,
        v,
        [""] * 27,
        ["L0", "L12", "L52", "NL0", "NL12", "NL52"],
        [40, 96],
        cmap=LinearSegmentedColormap.from_list("mat", [BLUE, "#fff8ef", RED]),
        quiet=True,
    )
    for j in [7.5, 16.5, 20.5]:
        a.axvline(j, c="white", lw=1.25)
    a.axhline(2.5, c="white", lw=1.25)
    a = add(
        p,
        r[1],
        "Reference switch",
        "long_skin",
        "The rank criterion in O applied at each follow-up. Eight people met it at both visits, nine at week 12 only, four at week 52 only and six at neither time. Ribbons encode participant counts.",
        (1, 9, 1, 8),
    )
    flow(
        a,
        ["Yes", "No"],
        ["Yes", "No"],
        pd.crosstab(long.switch12, long.switch52).loc[[1, 0], [1, 0]],
        [RED, BLUE],
    )
    a = add(
        p,
        r[2],
        "Residual IFN",
        "skin_programs",
        "Mean lesion minus concurrent NL rank in 27 people at each visit. T and M denote T cell and myeloid IFN scores. Both joint three-visit tests had q = 0.021 among 28 scores. Effects persisted for disjoint genes (only). Week 52 is descriptive with respect to treatment.",
        (15, 9, 3, 8),
    )
    a.set_xticks([0, 1, 2], ["W0", "W12", "W52"])
    a.set_ylabel("L − NL rank")
    for j, s in enumerate(["T_IFN", "M_IFN", "T_only", "M_only"]):
        u = rd("skin_programs").set_index("gene").loc[s, ["gap0", "gap12", "gap52"]]
        a.plot(
            [0, 1, 2],
            u,
            "o-" if j < 2 else "o--",
            color=[PURPLE, TEAL][j % 2],
            label=["T", "M", "T only", "M only"][j],
            lw=1.23,
            ms=3.2,
        )
    a.set_ylim(0, 19)
    a.legend(loc="upper right", ncol=2)
    mark(a, "q<0.045", (0.66, 0.48), align="center")
    writepages(p)


if __name__ == "__main__":
    F7()
