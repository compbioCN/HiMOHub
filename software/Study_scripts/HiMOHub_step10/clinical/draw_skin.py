from render import *

S = "GSE201827"
B = "GSE268958"
I = "GSE178228"
P = "E-MTAB-14509"
lab = {
    "T_IFN": "T IFN",
    "M_IFN": "Myel. IFN",
    "T_only": "T unique",
    "M_only": "M unique",
    "shared": "Shared",
    "T_cycle": "T cycle",
}


def corrplot(ax, g):
    hzero(ax)
    vzero(ax)
    ax.fill_between([-35, 0], 0, 45, color=GOLD, alpha=0.25, lw=0)
    for k, c in [("Pla12", BLUE), ("Sec12", RED)]:
        a = g[g.group == k]
        ax.scatter(a.vs_base, a.gap, s=13, color=c, ec="white", lw=0.18)
    ax.set(
        xlim=(-34, 34), ylim=(-16, 39), xlabel="Lesion − baseline NL", ylabel="Lesion − current NL"
    )
    key(ax, ["Drug", "Placebo"], [RED, BLUE], loc="upper left")


def trials(ax):
    t = rd("cross_test").query("contrast=='dL'")
    hzero(ax)
    for j, label in enumerate(["NL13", "SK17", "M_IFN"]):
        for i, (drug, vis) in enumerate([("Ixekizumab", [7, 14, 28]), ("Brodalumab", [28, 84])]):
            z = t[(t.score == label) & t.series.str.contains(drug)].copy()
            z = z.set_index(z.series.str.split("_").str[-1].astype(int)).loc[vis]
            x = np.arange(len(vis)) + i * 3.6 + (j - 1) * 0.17
            col = [RED, TEAL, PURPLE][j]
            ax.plot(x, z["mean"], c=col)
            for u, k in zip(x, z.itertuples()):
                interval(ax, u, (k.mean, k.lo, k.hi), col, False)
    ax.set(xlim=(-0.6, 5.2), ylim=(-62, 17), ylabel="Lesional Δ rank")
    ax.set_xticks([0, 1, 2, 3.6, 4.6], ["1", "2", "4", "4", "12"])
    ax.text(1, -57, "Ixeki.", ha="center")
    ax.text(3.8, -9, "Broda.", ha="center")
    key(ax, ["13", "17", "IFN"], [RED, TEAL, PURPLE], n=3, loc="upper center")


def main():
    p = Page("F7", height=242)
    d = get("skin").query('program=="SK1"')
    a = add(
        p,
        (0, 0, 57, 49),
        "Psoriasis",
        S,
        "visits",
        "Lesional (L) and nonlesional (NL) samples were paired within participant. At week 12, 33 secukinumab and 22 placebo recipients had both sites at both visits. A subset of 27 treated participants had all six samples, including week 52. Week 52 lacks a parallel placebo group.",
        (1, 7, 1, 1),
    )
    bare(a, 55, 41)
    for x, w in [(10, 0), (27, 12), (45, 52)]:
        icon(a, "skin", x, 31, 5.6)
        a.text(x, 21, "W" + str(w), ha="center")
    arr(a, 16, 31, 21, 31)
    arr(a, 33, 31, 39, 31)
    a.text(2, 14, "L and NL biopsies", weight="bold")
    a.text(2, 9, "Secukinumab 33")
    a.text(2, 3, "Placebo 22")
    for j, label in enumerate(["Lesion", "Nonlesional skin"]):
        ax = add(
            p,
            (57 + 63 * j, 0, 63, 49),
            label,
            S,
            "skin",
            "SK1 is the mean within-sample percentile rank of 30 genes learned in two distinct skin cohorts. Thin lines connect baseline and week 12 observations for the same person. Black intervals are 95% t intervals around group means.",
            (13, 8, 3, 10),
        )
        for i, (nm, c) in enumerate([("Sec12", RED), ("Pla12", BLUE)]):
            t = "NL"[1 - j]
            m = d[d.group == nm][[t + "0", t + "t"]].values.T
            x = np.array([0, 1]) + 2 * i
            ax.plot(x, m, c=c, alpha=0.38, lw=0.7)
            ax.plot(x, m.mean(axis=1), c="black", lw=1.1)
            for x0, v in zip(x, m):
                interval(ax, x0, mean_ci(v), "black", False)
        ax.set(xlim=(-0.24, 3.24), ylim=(47, 96), ylabel="SK1 rank")
        ax.set_xticks([0, 1, 2, 3], ["W0", "W12", "W0", "W12"])
        ax.set_xlabel("Drug         Placebo")
    z = rd("skin_genes")
    ax = add(
        p,
        (0, 49, 62, 58),
        "Week 12 treatment effects",
        S,
        "skin_genes",
        "Mean changes on the submitted log-intensity scale with secukinumab minus changes with placebo. Each point represents a gene in a fixed background of 15,537. Separate Welch tests with BH correction at each site identified 5,569 lesional and 14 nonlesional effects. Highlighted nonlesional hits include 13 decreases and one increase.",
        (13, 9, 4, 12),
    )
    ax.scatter(z.L12, z.N12, color=PAL[15], s=3, lw=0, alpha=0.5, rasterized=True)
    hzero(ax)
    vzero(ax)
    for mask, c in [(z.SK1, PURPLE), (z.Nq < 0.05, RED)]:
        q = z[mask]
        ax.scatter(q.L12, q.N12, color=c, ec="white", lw=0.3, s=15)
    ax.set(xlim=(-7, 3.2), ylim=(-4.2, 1.75), xlabel="Lesion Δ intensity", ylabel="NL Δ intensity")
    key(ax, ["SK1", "NL hits"], [PURPLE, RED], loc="upper left", n=2)
    for g, dx, dy in [("SERPINB4", 0.14, -0.19), ("PI3", 0.2, -0.47), ("TCN1", -0.93, 0.18)]:
        h = z[z.gene == g].iloc[0]
        ax.text(h.L12 + dx, h.N12 + dy, g)
    ax = add(
        p,
        (62, 49, 59, 58),
        "Nonlesional genes",
        S,
        "skin_genes",
        "All 13 significant decreases in nonlesional tissue belong to SK1. FLRT1 increased. Two columns show the same genes in lesional and nonlesional tissue. Colors encode mean changes relative to placebo, capped at ±4 intensity units.",
        (19, 8, 3, 6),
    )
    q = z[z.Nq < 0.05].sort_values("N12")
    ax.imshow(
        q[["L12", "N12"]].values,
        vmin=-4,
        vmax=4,
        cmap=divpal("#67A6D1", RED),
        interpolation="nearest",
        aspect="auto",
    )
    ax.set_yticks(np.arange(len(q)), q.gene)
    ax.set_xticks([0, 1], ["L", "NL"])
    ax.tick_params(length=0)
    for k in ax.spines.values():
        k.set_visible(False)
    for i in range(len(q) - 1):
        ax.axhline(i + 0.5, c="white", lw=0.7)
    for j, col in enumerate(["L12", "N12"]):
        for i, u in enumerate(q[col]):
            ax.text(j, i, f"{u:.1f}".replace("-", "−"), va="center", ha="center")
    ax = add(
        p,
        (121, 49, 62, 58),
        "Lesional response",
        I + " and " + B,
        "cross_test",
        "Independent within-person lesional rank changes on ixekizumab at weeks 1, 2 and 4 (27, 24, 27 participants) and brodalumab at weeks 4 and 12 (35, 33). The 13 genes identified in nonlesional skin, the remaining 17 SK1 genes and the atlas myeloid IFN program are projected into each dataset. Intervals are pointwise 95% t intervals. Neither study supplied concurrent nonlesional samples for this comparison.",
        (13, 8, 3, 12),
    )
    trials(ax)
    ax.set_xlabel("Treatment week")
    ax = add(
        p,
        (0, 107, 61, 52),
        "Reference at week 12",
        S,
        "skin",
        "The same follow-up lesional SK1 score compared with baseline and concurrent NL skin. The shaded quadrant contains participants at or below their baseline NL level but above their current NL level. This occurred in 20 of 33 secukinumab and 0 of 22 placebo recipients. Archived two-sided Fisher test BH q = 0.000171 over 120 programs and two criteria.",
        (13, 8, 3, 12),
    )
    corrplot(ax, d)
    ax = add(
        p,
        (61, 107, 59, 52),
        "SK1 contrasts",
        S,
        "interaction",
        "Difference in mean changes between treatment arms with Welch 95% intervals. L − NL denotes the interaction of site, time and treatment. Units are within-sample percentile rank points.",
        (15, 9, 3, 12),
    )
    vzero(ax)
    q = get("interaction").query('program=="SK1"')
    for i, h in enumerate(["dL", "dN", "interaction"]):
        z1 = q[q.measure == h].iloc[0]
        interval(ax, i, z1[["delta", "lo", "hi"]], [RED, TEAL, PURPLE][i])
        ax.text(z1.delta, i - 0.23, f"{z1.delta:.1f}".replace("-", "−"), ha="center")
    pin(ax, ["L", "NL", "L − NL"], 0.71)
    ax.set(xlabel="Drug − placebo", xlim=(-32, 3))
    ax = add(
        p,
        (120, 107, 63, 52),
        "Reference switches",
        S,
        "long_skin",
        "Among 27 participants with all visits, eight met the shaded-quadrant criterion twice, nine only at week 12, four only at week 52 and six at neither visit. Counts are participants, and no placebo arm was available at week 52.",
        (1, 9, 1, 8),
    )
    t = rd("long_skin")
    flow(
        ax,
        ["Yes", "No"],
        ["Yes", "No"],
        pd.crosstab(t.switch12, t.switch52).loc[[1, 0], [1, 0]],
        [RED, BLUE],
    )
    ax = add(
        p,
        (0, 159, 86, 43),
        "Paired SK1 trajectories",
        S,
        "long_skin",
        "Each column is one treated participant, ordered by week 12 and 52 switch status and the week 12 lesion versus NL difference. Each person contributes six samples. Values are SK1 mean percentile ranks.",
        (13, 8, 12, 6),
    )
    mat = t.sort_values(["switch12", "switch52", "current12"], ascending=False)[
        ["L0", "L12", "L52", "N0", "N12", "N52"]
    ].values.T
    im = ax.imshow(mat, cmap=divpal(), vmin=10, vmax=90, interpolation="nearest", aspect="auto")
    ax.set_yticks(range(6), ["L0", "L12", "L52", "NL0", "NL12", "NL52"])
    ax.set_xticks([0, 7, 16, 20, 26], [1, 8, 17, 21, 27])
    ax.tick_params(length=0)
    ax.axhline(2.5, c="white", lw=1.2)
    for j in [7.5, 16.5, 20.5]:
        ax.axvline(j, c="white", lw=1)
    p.fig.colorbar(im, cax=p.sub((76, 167, 2, 29)), ticks=[10, 50, 90])
    ax = add(
        p,
        (86, 159, 97, 43),
        "Lesion minus concurrent NL",
        S,
        "skin_programs",
        "Mean paired gap at each visit for the 27 participants with complete follow-up. A joint test asked whether the direction held at baseline, week 12 and week 52. We used twice the smaller of the maximum one-sided P values in each direction and BH correction across 28 projected sets. The T cell and myeloid IFN programs both passed, including after exclusion of their common genes. Bulk projections do not identify the expressing cell.",
        (22, 8, 3, 7),
    )
    a = (
        rd("skin_programs")
        .set_index("gene")
        .loc[["SK1", "T_IFN", "M_IFN", "T_only", "M_only", "shared"]]
    )
    arr0 = a[["gap0", "gap12", "gap52", "qJoint"]].values
    mtx = arr0.copy()
    mtx[:, -1] = np.where(mtx[:, -1] < 0.05, -11, 0)
    draw_hm(
        ax,
        mtx,
        ["W0", "W12", "W52", "Joint q"],
        [lab.get(g, g) for g in a.index],
        [-17, 17],
        divpal(PAL[15], PAL[11]),
        zlabels=[[f"{u:.1f}" if i < 3 else f"{u:.3f}" for i, u in enumerate(row)] for row in arr0],
    )
    ax = add(
        p,
        (0, 202, 95, 40),
        "PSORT skin and blood",
        P,
        "psort_tissue",
        "Skin minus whole-blood change in the fixed IFN score from baseline in paired samples from adalimumab (28) and ustekinumab (32) recipients. Each comparison uses within-person differences with 95% t intervals.",
        (24, 8, 3, 12),
    )
    u = get("psort_tissue").query("program=='IFN'")
    vzero(ax)
    for i, ky in enumerate(["adalimumab", "ustekinumab"]):
        for j, w in enumerate([1, 12]):
            v = u[(u.group == ky) & (u.week == w)].iloc[0]
            interval(ax, i + 0.29 * (j - 0.5), v[["effect", "lo", "hi"]], [BLUE, RED][j])
    pin(ax, ["Adalimumab", "Ustekinumab"])
    ax.set(ylim=(1.5, -1.16), xlabel="Skin − blood Δ IFN")
    key(ax, ["Week 1", "Week 12"], [BLUE, RED], loc="upper left", n=2)
    ax = add(
        p,
        (95, 202, 88, 40),
        "PSORT week 12",
        P,
        "psort",
        "Paired IFN changes from baseline in the same 60 participants. The rank correlation adjusted for drug was −0.026. A treatment-stratified permutation test yielded BH q = 0.939 across 54 comparisons.",
        (14, 8, 4, 12),
    )
    v = get("psort").query("week==12")
    ax.scatter(
        v.skin, v.blood, c=np.where(v.drug.eq("adalimumab"), PURPLE, TEAL), s=10, lw=0.2, ec="white"
    )
    hzero(ax)
    vzero(ax)
    ax.set(xlabel="Skin Δ IFN", ylabel="Blood Δ IFN")
    key(ax, ["Adalimumab", "Ustekinumab"], [PURPLE, TEAL], loc="upper center", n=2)
    ax.set_ylim(top=v.blood.max() + 18)
    p.save()
    write()


if __name__ == "__main__":
    main()
