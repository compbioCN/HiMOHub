from art import *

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


def f7():
    p = Page("F7", height=218)
    for i, (name, k) in enumerate([("Lesional skin", "L"), ("Nonlesional skin", "N")]):
        ax = add(
            p,
            (i * 59, 0, 59, 54),
            name,
            G,
            "skin",
            "Bulk SK1 score in "
            + name.lower()
            + ". Each line joins two biopsies from one person. Thick lines show means and 95% t intervals in participants with both sites at baseline and week 12. Secukinumab, n = 33. Placebo, n = 22.",
            (13, 9, 2, 7),
        )
        for j, g in enumerate([sec, pl]):
            x = np.array([0, 1]) + (j - 0.5) * 0.11
            arr = g[[k + "0", k + "t"]].values
            ax.plot(x, arr.T, lw=0.5, c=cc[j], alpha=0.3)
            ax.plot(x, arr.mean(0), color=cc[j], lw=2.1)
            for pos, col in zip(x, arr.T):
                interval(ax, pos, mean_ci(col), cc[j], False, sz=5.4)
        ax.set(xlim=(-0.28, 1.28), ylim=(29, 96), ylabel="SK1 score")
        ax.set_xticks([0, 1], ["Baseline", "Week 12"])
        key(ax, names, cc, loc="lower left")
    ax = add(
        p,
        (118, 0, 65, 54),
        "Treatment effects",
        G,
        "interaction",
        "Change with secukinumab minus change with placebo at week 12. The final row subtracts the nonlesional contrast from the lesional contrast using the same participants. Welch 95% confidence intervals. The three-way interaction is −11.27 points (−17.19 to −5.36).",
        (26, 10, 4, 12),
    )
    vzero(ax)
    e = get("interaction").query("program=='SK1'").set_index("measure")
    for i, (k, c) in enumerate(zip(["dL", "dN", "interaction"], [RED, BLUE, PURPLE])):
        interval(ax, i, e.loc[k, ["delta", "lo", "hi"]], c)
    pin(ax, ["Lesional", "Nonlesional", "Difference"])
    ax.set(xlim=(-32, 3), xlabel="Change vs placebo")
    ax.set_xticks([-30, -20, -10, 0])
    ax = add(
        p,
        (0, 54, 66, 55),
        "Reference switch",
        G,
        "skin",
        "Each point shows the week 12 lesional score minus the same person’s nonlesional score at baseline (x) or at week 12 (y). The shaded quadrant indicates a nonpositive difference at baseline reference and a positive difference at the concurrent reference. This occurred in 20/33 treated and 0/22 placebo participants. Two-sided Fisher test, archived BH q = 0.000171 for 120 programs and two criteria.",
        (13, 9, 3, 12),
    )
    hzero(ax)
    vzero(ax)
    ax.add_patch(Rectangle((-26, 0), 26, 30, fc=GOLD, alpha=0.27, lw=0))
    for g, c in zip([pl, sec], cc[::-1]):
        ax.scatter(g.vs_base, g.gap, s=13, color=c, lw=0.35, ec="white")
    ax.set(
        xlim=(-26, 43), ylim=(-16, 30), xlabel="Lesion − baseline NL", ylabel="Lesion − week 12 NL"
    )
    ax.set_xticks([-20, 0, 20, 40])
    ax.set_yticks([-10, 0, 10, 20, 30])
    mark(ax, "20/33", (0.03, 0.99))
    ax = add(
        p,
        (66, 54, 60, 55),
        "Week 12 references",
        G,
        "skin",
        "The same 33 treated lesional scores are compared with baseline and concurrent nonlesional skin (NL) and the median across 17 healthy controls. Lines join repeated values for one person. Black points show mean differences and 95% t intervals conditional on the healthy median.",
        (13, 9, 3, 11),
    )
    ax.plot(
        [0, 1, 2], sec[["vs_base", "gap", "vs_healthy"]].values.T, color=PAL[13], lw=0.7, alpha=0.46
    )
    hzero(ax)
    for j, k in enumerate(["vs_base", "gap", "vs_healthy"]):
        ax.scatter([j] * len(sec), sec[k], s=7, c=RED, lw=0.2, ec="white")
        interval(ax, j, mean_ci(sec[k]), "black", False, sz=5.3)
    ax.set(xlim=(-0.45, 2.47), ylim=(-28, 38), ylabel="Lesion − reference")
    ax.set_xticks(range(3), ["Baseline\nNL", "Week 12\nNL", "Healthy"])
    ax = add(
        p,
        (126, 54, 57, 55),
        "Switch persistence",
        G,
        "transition",
        "Of 27 originally treated participants with all six biopsies, eight met the reference switch criterion at both visits, nine only at week 12, four only at week 52 and six at neither. Numbers count people. There is no concurrent week 52 placebo comparator.",
        (1, 11, 1, 10),
    )
    mat = get("transition").pivot(index="Sec12", columns="Sec52", values="n").to_numpy()[::-1, ::-1]
    flow(ax, ["Yes\n17", "No\n10"], ["Yes\n12", "No\n15"], mat, [RED, BLUE])
    ax = add(
        p,
        (0, 109, 91, 54),
        "Lesional changes across studies",
        G + ", GSE268958, GSE157194",
        "skin",
        "Within-person change in the bulk SK1 score and 95% t intervals in psoriasis (secukinumab, placebo and brodalumab at week 12) or atopic dermatitis (dupilumab and cyclosporine at month 3). Each drug is compared with its own baseline. Coverage and gene backgrounds differ across studies.",
        (31, 9, 4, 12),
    )
    vzero(ax)
    for j, (group, c) in enumerate(
        zip(["Sec12", "Pla12", "Bro12", "Dup3", "Cyc3"], [RED, BLUE, TEAL, PURPLE, PAL[3]])
    ):
        g = d[d.group == group]
        interval(ax, j, mean_ci(g.dL), c)
        ax.scatter(
            g.dL, j + rng.uniform(-0.23, 0.23, len(g)), color=c, s=6, lw=0, alpha=0.36, zorder=1
        )
    pin(ax, ["Secukinumab", "Placebo", "Brodalumab", "Dupilumab", "Cyclosporine"])
    ax.set_xlabel("Lesional SK1 change")
    ax = add(
        p,
        (91, 109, 92, 54),
        "Skin and blood responses",
        P,
        "psort_tissue",
        "Difference between paired changes in skin and whole blood for the fixed IFN expression score in psoriasis. In 28 adalimumab and 32 ustekinumab recipients the mean skin response diverged from blood by week 12. Intervals are paired t intervals.",
        (30, 9, 3, 12),
    )
    e = get("psort_tissue").query("program=='IFN' and group!='combined'")
    vzero(ax)
    for i, k in enumerate(tx):
        for wk, mark0, o in [(1, "o", -0.16), (12, "s", 0.16)]:
            r = e[(e.week == wk) & (e.group == k.lower())].iloc[0]
            interval(ax, i + o, [r.effect, r.lo, r.hi], clr[i], mark=mark0)
    pin(ax, tx, 0.68)
    ax.set(xlabel="IFN change, skin − blood", xlim=(-39, 17), ylim=(1.55, -0.95))
    ax.legend(
        [Line2D([0], [0], marker=m, c="black", ls="none", ms=4) for m in ["o", "s"]],
        ["Week 1", "Week 12"],
        loc="upper left",
        ncol=2,
    )
    ax = add(
        p,
        (0, 163, 91, 55),
        "Within-person IFN changes",
        P,
        "psort",
        "Skin and blood IFN changes from baseline to week 12 in the same participants. Partial Spearman correlation adjusted for treatment, ρ = −0.026. Treatment-stratified permutation test, BH q = 0.939 across 54 comparisons.",
        (14, 9, 4, 12),
    )
    hzero(ax)
    ax.axvline(0, ymax=0.8, lw=0.72, color="black", ls=(0, (2.5, 3)), zorder=0)
    for drug, c in zip(tx, clr):
        g = skin[(skin.week == 12) & (skin.drug == drug.lower())]
        ax.scatter(g.skin, g.blood, s=13, c=c, lw=0.35, ec="white")
    ax.set(ylim=(-28, 33), xlim=(-65, 45), xlabel="Skin IFN change", ylabel="Blood IFN change")
    key(ax, tx, clr, loc="upper left", n=2)
    mark(ax, "ρ = −0.03", (0.97, 0.06), "right", "bottom")
    ax = add(
        p,
        (91, 163, 92, 55),
        "Week 12 PASI improvement",
        P,
        "psort",
        "PASI improvement is 100 × (1 − follow-up PASI/baseline PASI). Association with concurrent skin IFN change, treatment-adjusted rank ρ = −0.231 and BH q = 0.517. These concurrent associations are separate from early prediction in S10.",
        (15, 9, 4, 12),
    )
    for drug, c in zip(tx, clr):
        g = skin[(skin.week == 12) & (skin.drug == drug.lower())]
        ax.scatter(g.skin, g.pasi, s=13, c=c, lw=0.35, ec="white")
    ax.set(xlim=(-65, 45), ylim=(-24, 112), xlabel="Skin IFN change", ylabel="PASI reduction (%)")
    mark(ax, "ρ = −0.23", (0.97, 0.07), "right", "bottom")
    p.save()


def s10():
    p = Page("S10", height=171)
    ax = add(
        p,
        (0, 0, 90, 56),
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
            ax.text(w + 1, y, str(int(w)), va="center")
    pin(ax, ["Secukinumab", "Placebo", "Dupilumab", "Cyclosporine"])
    ax.set(xlim=(0, 45), ylim=(3.57, -1.18), xlabel="Participants")
    key(ax, ["Lesion pair", "All four"], [BLUE, TEAL], loc="upper left", n=2, shape="s")
    ax = add(
        p,
        (90, 0, 93, 56),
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
        (0, 56, 90, 58),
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
        (90, 56, 93, 58),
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
        (0, 114, 90, 57),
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
        (90, 114, 93, 57),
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
    p.save()


if __name__ == "__main__":
    f7()
    s10()
    write()
