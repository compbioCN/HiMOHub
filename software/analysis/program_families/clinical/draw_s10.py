from render import *

G = "GSE201827"
P = "E-MTAB-14509"
all_skin = get("skin")
d = all_skin[all_skin.program == "SK1"].copy()
sec = d[d.group == "Sec12"]
pl = d[d.group == "Pla12"]
late = d[d.group == "Sec52"]
skin = get("psort")
cc = [RED, BLUE]
clr = [PURPLE, TEAL]
names = ["Secukinumab", "Placebo"]
tx = ["Adalimumab", "Ustekinumab"]


def s10():
    p = Page("S10", height=244)
    ax = add(
        p,
        (0, 0, 90, 47),
        "Paired skin sampling",
        G + ", GSE157194",
        "visits",
        "Counts with paired lesional biopsies and with all four biopsies. Psoriasis at week 12 and atopic dermatitis at month 3. Thirty participants in the original secukinumab arm had all four samples at week 52 and 27 had both follow-ups.",
        (30, 9, 4, 12),
    )
    t = get("visits").set_index("group").loc[["Sec12", "Pla12", "Dup3", "Cyc3"]]
    for i, (k, r) in enumerate(t.iterrows()):
        for j, w, c in [(0, r.paired, BLUE), (1, r.all4, TEAL)]:
            y = i + (j - 0.5) * 0.36
            ax.barh(y, w, height=0.32, color=c)
            if j == 1:
                ax.text(r.paired + 1, i, f"{int(r.paired)} / {int(r.all4)}", va="center")
    pin(ax, ["Secukinumab", "Placebo", "Dupilumab", "Cyclosporine"])
    ax.set(xlim=(0, 53), ylim=(3.57, -1.18), xlabel="Participants")
    key(ax, ["Lesion pair", "All four"], [BLUE, TEAL], loc="upper left", n=2, shape="s")
    ax = add(
        p,
        (90, 0, 93, 47),
        "Baseline balance",
        G,
        "skin",
        "Baseline standardized differences between the complete four-biopsy groups at week 12 and between the six-biopsy subset and the six treated participants lacking a complete later visit. Standardization uses the square root of the mean of the two variances.",
        (27, 9, 5, 12),
    )
    vzero(ax)
    both = sec.person.isin(late.person)
    for i, k in enumerate(["L0", "N0", "start"]):
        for j, (g, h) in enumerate([(sec, pl), (sec[both], sec[~both])]):
            v = (g[k].mean() - h[k].mean()) / np.sqrt((g[k].var() + h[k].var()) * 0.5)
            ax.scatter(v, i + (j - 0.5) * 0.32, color=[RED, PURPLE][j], s=21)
    pin(ax, ["Lesional", "Nonlesional", "Difference"])
    ax.set(ylim=(2.56, -1.55), xlabel="Standardized difference")
    key(ax, ["Drug vs placebo", "Both vs week 12 only"], [RED, PURPLE], loc="upper left")
    ax = add(
        p,
        (0, 47, 90, 47),
        "Switch thresholds",
        G,
        "margins",
        "Proportion with follow-up lesion at least the plotted margin below baseline nonlesional skin and more than that margin above concurrent nonlesional skin. These are sensitivity thresholds in rank points. No technical variance cutoff was inferred.",
        (14, 9, 4, 12),
    )
    for k, c, name in zip(
        ["Sec12", "Sec52", "Pla12"],
        [RED, TEAL, BLUE],
        ["Secukinumab, week 12", "Secukinumab, week 52", "Placebo, week 12"],
    ):
        g = get("margins").query("group==@k")
        ax.step(g.margin, 100 * g.rate, color=c, lw=1.55, where="post", label=name)
    ax.set(
        xlim=(-0.3, 20.5), ylim=(-4, 69), xlabel="Margin (SK1 points)", ylabel="Participants (%)"
    )
    ax.legend(loc="upper right")
    ax = add(
        p,
        (90, 47, 93, 47),
        "Missing visits",
        G,
        "gap",
        "Mean lesional minus concurrent nonlesional score in all available samples, the 27 people at both visits, a random-intercept model and inverse-probability weighting. The probability model uses the two baseline scores among 36 original treated participants with at least one complete follow-up.",
        (28, 9, 5, 12),
    )
    g = get("gap")
    for i, k in enumerate(["Available", "Both visits", "Mixed model", "Weighted"]):
        x = g[g.subset == k].set_index("arm").loc[["Sec12", "Sec52"], "estimate"].values
        ax.plot(x, [i, i], lw=1, c="black")
        ax.scatter(x, [i, i], s=22, c=[RED, TEAL], zorder=3)
    pin(ax, ["Available", "Both visits", "Mixed model", "Weighted"])
    ax.set(xlim=(3.8, 5.6), ylim=(3.6, -1.3), xlabel="Lesion − concurrent NL")
    key(ax, ["Week 12", "Week 52"], [RED, TEAL], loc="upper center", n=2)
    ax = add(
        p,
        (0, 94, 90, 48),
        "Other reference tissues",
        "GSE268958, GSE157194",
        "skin",
        "Residual lesional score relative to baseline nonlesional skin for all four comparisons. In psoriasis the second reference is the median of 19 healthy samples. In atopic dermatitis it is concurrent nonlesional skin. Means and 95% t intervals treat external medians as fixed.",
        (32, 9, 3, 12),
    )
    ax.axvline(0, ymax=0.83, lw=0.72, color="black", ls=(0, (2.5, 3)), zorder=0)
    for i, k in enumerate(["Bro4", "Bro12", "Dup3", "Cyc3"]):
        z = d[d.group == k]
        interval(ax, i - 0.18, mean_ci(z.vs_base), GOLD)
        interval(ax, i + 0.18, mean_ci(z.vs_healthy if i < 2 else z.gap), [BLUE, TEAL][int(i >= 2)])
    pin(ax, ["Brodalumab 4w", "Brodalumab 12w", "Dupilumab 3m", "Cyclosporine 3m"])
    ax.set(ylim=(3.54, -1.32), xlabel="Lesion − reference")
    key(ax, ["Early NL", "Healthy", "Late NL"], [GOLD, BLUE, TEAL], loc="upper left", n=3)
    ax = add(
        p,
        (90, 94, 93, 48),
        "Early prediction of PASI response",
        P,
        "psort_perf",
        "Improvement in mean absolute error over a drug-only model for week 12 PASI reduction. Predictors were measured by week 1. Ridge penalties were tuned in inner folds. Scores average ten rounds of fivefold held-out predictions per person. Bars are 95% paired bootstrap intervals conditional on predictions.",
        (30, 9, 4, 12),
    )
    vzero(ax)
    t = get("psort_perf").set_index("features")
    for i, (k, c) in enumerate(zip(["Week 1 IFN", "Week 1 PASI", "Both"], [PURPLE, TEAL, BLUE])):
        interval(ax, i, t.loc[k, ["gain", "gain_low", "gain_high"]], c)
    pin(ax, ["Week 1 IFN", "Week 1 PASI", "Both"])
    ax.set(xlabel="MAE reduction (points)", xlim=(-0.40, 0.2))
    ax = add(
        p,
        (0, 142, 60, 50),
        "Matched genes",
        G,
        "gene_null",
        "We shuffled membership in the 30-gene SK1 set 100,000 times within strata of baseline nonlesional mean and variability. Each stratum was defined by deciles of both measures. The observed overlap with the 13 lowered genes was 13. This descriptive gene-set null ignores gene covariance.",
        (14, 9, 4, 13),
    )
    y = rd("gene_null")
    ax.bar(y.overlap, y.permutations, color=BLUE, width=0.84)
    ax.axvline(13, ls="--", c=RED, lw=1)
    mark(ax, "Observed 13", (0.85, 0.91), "right")
    ax.set(xlim=(-0.6, 14), xlabel="Overlap with SK1", ylabel="Permutations")
    ax.set_xticks([0, 4, 8, 13])
    ax.set_yticks([0, 20000, 40000, 60000], ["0", "20k", "40k", "60k"])
    ax = add(
        p,
        (60, 142, 66, 50),
        "Nonlesional response",
        G,
        "cross_trial",
        "Change in nonlesional rank from baseline to week 12 on secukinumab, using the 13 selected downregulated genes and the other 17 SK1 genes. Points are participants and each line joins one participant. The 13-gene subset was selected in this cohort.",
        (14, 9, 4, 9),
    )
    z = (
        rd("cross_trial")
        .query('series=="GSE201827_Secukinumab_84"')
        .pivot(index="person", columns="score", values="dN")[["NL13", "SK17"]]
    )
    hzero(ax)
    ax.plot([0, 1], z.values.T, c=TEAL, lw=0.74, alpha=0.65, marker="o", ms=2.4)
    for j, k in enumerate(z):
        interval(ax, j, mean_ci(z[k]), "black", False)
    ax.set(xlim=(-0.3, 1.3), ylabel="NL Δ rank")
    ax.set_xticks([0, 1], ["13 genes", "Other 17"])
    ax = add(
        p,
        (126, 142, 57, 50),
        "PASI at week 12",
        P,
        "psort",
        "Concurrent changes in skin IFN and Psoriasis Area and Severity Index. Improvement is 100 times one minus the ratio of follow-up to baseline PASI. Treatment-adjusted rank correlation −0.231, BH q = 0.517.",
        (13, 9, 4, 13),
    )
    b = skin.query("week==12")
    scatter(
        ax,
        b.skin,
        b.pasi,
        np.where(b.drug.eq("adalimumab"), PURPLE, TEAL),
        "Skin Δ IFN",
        "PASI reduction (%)",
    )
    ax.set_ylim(top=180)
    ax.set_yticks([0, 50, 100])
    key(ax, tx, clr, loc="upper left")
    ax = add(
        p,
        (0, 192, 183, 52),
        "Treatment-associated changes across 61 bulk contrasts",
        "cohort inventory treatment cohorts",
        "treatment",
        "Columns are 38 microarray and 23 bulk RNA-seq comparisons from 29 project identifiers in ten disease groups. Colored bars identify active interventions and black bars identify placebo. A comparison may share participants with another column. Rows show the eight programs with largest median absolute project-level change among those covered in at least 20 active-treatment projects. To rank programs, we first took medians of active-arm effects per project. The heatmap uses signed within-study changes in rank points, capped at ±12. Light tan marks unavailable estimates. These exploratory contrasts use published sample groupings. The nine older single-cell contrasts were excluded.",
        (23, 11, 15, 9),
    )
    v = rd("treatment").dropna(subset="display").copy()
    a = v.sort_values(["disease_id", "project", "role", "drug", "visit"]).drop_duplicates("model")
    m = v.pivot(index="display", columns="model", values="effect").reindex(columns=a.model)
    assert len(a) == 61
    cm = divpal()
    cm.set_bad("#F6EBCB")
    im = ax.imshow(m, vmin=-12, vmax=12, cmap=cm, interpolation="nearest", aspect="auto")
    ax.set_yticks(
        range(8),
        [
            "M CCL20",
            "NK IFI44L",
            "Epi DUOXA2",
            "B IFIT3",
            "DC EPSTI1",
            "M EPSTI1",
            "EC CXCL8",
            "EC MCL1",
        ],
    )
    ax.tick_params(axis="both", length=0)
    n = a.groupby("disease_id").size().values
    ends = n.cumsum() - 0.5
    for k in ends[:-1]:
        ax.axvline(k, c="black", lw=0.55)
    ax.set_xticks(ends - n / 2)
    ax.set_xticklabels(["RA", "SSc", "Still", "CD", "UC", "Asth.", "MS", "PsO", "AD", "PD"])
    for i, t0 in enumerate(ax.get_xticklabels()):
        if i in [2, 5, 9]:
            t0.set_y(-0.111)
    for j, u in enumerate(a.itertuples()):
        ax.add_patch(
            Rectangle(
                (j - 0.5, -1.17),
                1,
                0.48,
                fc=TEAL if u.role == "active" else "black",
                ec="none",
                clip_on=False,
            )
        )
    p.fig.colorbar(im, cax=p.sub((170, 203, 2, 32)), ticks=[-12, -6, 0, 6, 12])
    p.save()


if __name__ == "__main__":
    s10()
    write()
