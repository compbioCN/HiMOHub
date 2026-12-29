from style import *

DX = ["CD", "UC"]
DC = [PURPLE, TEAL]
V = get("verse")
W = grab("verse_folds")
U = grab("ibdome_scores").query("index_visit")
Z = grab("ibdome_shared").sort_values("q_adj")
S = Z.query("q_adj<.05").feature.tolist()
F = grab("ibdome_fit")
same = " In IBDverse, 84 donors with Crohn disease (CD) had both blood and ileum profiled, 43 with inflamed and 41 with uninflamed ileum. Each dot is a donor."
inf = " Red indicates inflamed ileum and blue uninflamed ileum."
ips = " IBDome includes 118 CD and 68 ulcerative colitis (UC) participants. Each contributed one index tissue, local histology and matched serum."
adjust = " Separate HC3 models for CD and UC adjust for age, sex, specimen type, ileal site, center and the published serum IPSS. Estimates are in SD units."
mdl = " For each family, we used the larger two-sided P value for matching signs in CD and UC and set P to one for opposing signs. Benjamini–Hochberg (BH) correction covered 36 jointly measurable families."
col = np.where(V.status.eq("inflamed"), RED, BLUE)
COM = " The same donors contribute to multiple panels. Scores use the atlas family genes remaining after exclusion of IBDverse from gene voting. The panel label gives the lead gene of the full family."


def scatterp(ax, x, y, cc, xlabel, ylabel, inc=0.2):
    pear(ax, x, y, cc, xlabel, ylabel)
    ll, hh = ax.get_ylim()
    ax.set_ylim(ll, hh + (hh - ll) * inc)


def paired(p, box, d, k):
    q = grab("paired_points").query("dx==@d and program==@k")
    n = len(q)
    s = grab("paired_permutation").query("dx==@d and program==@k").iloc[0]
    ax = add(
        p,
        box,
        d + " " + k,
        "paired_points",
        f"Paired differences for {names[k]} ({k}) in {n} participants with {d}. Both axes are same-day colorectal minus ileal measurements. The two sites share one serum value. Spearman ρ = {s.rho:.3f}, BH q = {s.q:.4g} across 76 comparisons using 50,000 within-disease permutations. Anatomical baseline expression may differ between sites. The fitted line is descriptive.",
        (13, 8, 3, 11),
    )
    hzero(ax)
    vzero(ax)
    scatterp(ax, q.d_hist, q.d_score, DC[DX.index(d)], "Δ histology", "Δ RNA score", 0.08)
    ax.texts[-1].set_bbox(dict(fc="white", ec="none", pad=0.25))
    ax.texts[-1].set_text("ρ " + f2(s.rho) + "  " + pnum(s.q, "q"))


def heat_verse(p, box):
    u = grab("verse_link")
    ax = add(
        p,
        box,
        "Blood–ileum, q<0.05",
        "verse_link",
        "Partial rank correlations after adjustment for cell counts and mapped library sizes in both compartments, accession pair and inflammation. Rows comprise all programs with at least one significant adjusted slope at BH q < 0.05. From left to right each letter pair links a blood and an ileal cell population. M, myeloid cells. T, T cells. E, epithelium."
        + COM,
        (17.5, 8, 12, 9),
    )
    colids = [
        (x, y)
        for x in ["MonoMac_blood", "T_blood"]
        for y in ["MonoMac_ileum", "T_ileum", "Epithelial_ileum"]
    ]
    rows = ["IFN", "PF016", "PF020", "PF027", "PF021", "PF008"]
    assert set(rows) == set(u[u.q_adj < 0.05].program)
    m = u.pivot(index="program", columns=["blood", "ileum"], values="rho_partial").loc[rows, colids]
    hm(p, ax, m, ["MM", "MT", "ME", "TM", "TT", "TE"], keys(rows), [-0.6, 0.6], angle=44)
    ax.axvline(2.5, lw=2, c="white")
    q = u.pivot(index="program", columns=["blood", "ileum"], values="q_adj").loc[rows, colids]
    for y, x in zip(*np.where(q.to_numpy() < 0.05)):
        ax.add_patch(Rectangle((x - 0.43, y - 0.43), 0.86, 0.86, fc="none", ec="black", lw=0.7))
    p.legs[-1][-1] += " Outlined cells have BH q < 0.05 across 204 adjusted tests."


def coh(p, box, ctrl):
    v = F[F.feature.isin(S)]
    a = add(
        p,
        box,
        "Both diseases" if ctrl else "Centers, q<0.05",
        "ibdome_fit",
        (
            "Independent regression estimates for all ten families meeting the joint threshold. Points show standardized slopes and 95% t intervals."
            + adjust
            + mdl
            if ctrl
            else "Spearman correlations between each jointly associated family and histology within Berlin (B) and Erlangen (E). Rows ordered as in the adjacent regression plot. Colors give correlations before adjustment."
        ),
        (19, 8, 3 if ctrl else 10, 10.7),
    )
    if ctrl:
        vzero(a)
        pin(a, keys(S))
        a.set(ylim=(9.6, -1.87), xlabel="Adjusted β")
        for i, k in enumerate(S):
            for j, d in enumerate(DX):
                interval(
                    a,
                    i + (j - 0.5) * 0.39,
                    v.query("feature==@k and dx==@d").iloc[0][["beta", "lo", "hi"]],
                    DC[j],
                    sz=4,
                )
        key(a, DX, DC, n=2, loc="upper center")
        a.set_xlabel("Adjusted β   q<0.05")
    else:
        t = pd.concat(
            [v[v.dx == d].set_index("feature").loc[S, ["Berlin", "Erlangen"]] for d in DX], axis=1
        )
        hm(
            p,
            a,
            t,
            ["B", "E", "B", "E"],
            keys(S),
            [0, 1],
            cmap=LinearSegmentedColormap.from_list("pink", ["#F8F1EC", PAL[3], "#9E3449"]),
        )
        a.axvline(1.5, lw=2, c="white")
        a.set_xlabel("CD       UC")
        t0 = (
            grab("center_correlations")
            .pivot(index="program", columns=["dx", "center"], values="q")
            .loc[S, [(dx, c) for dx in DX for c in ["Berlin", "Erlangen"]]]
        )
        for y, x in zip(*np.where(t0.to_numpy() < 0.05)):
            a.add_patch(Rectangle((x - 0.45, y - 0.44), 0.90, 0.88, fc="none", ec="black", lw=0.7))
        p.legs[-1][-1] += " Outlines indicate q < 0.05 across all 144 correlations."


def F6():
    p = Page("F6", height=247)
    r = panelrow(0, 48, [43, 43, 40, 57])
    for i, (k, t) in enumerate([("MonoMac", "Myeloid IFN"), ("Epithelial", "Epithelial IFN")]):
        ax = add(
            p,
            r[i],
            t,
            "verse",
            "Blood myeloid IFN and ileal "
            + ("myeloid" if i == 0 else "epithelial")
            + " IFN. A fixed ten-gene interferon score was measured on donor pseudobulks. Lines are ordinary fits with pointwise 95% bands. Coefficients are Spearman correlations."
            + same
            + inf,
        )
        scatterp(
            ax, V.IFN_MonoMac_blood, V["IFN_" + k + "_ileum"], col, "Blood IFN", "Ileal IFN", 0.095
        )
    a = add(
        p,
        r[2],
        "Lineage gap",
        "verse_gap",
        "Blood score association with ileal myeloid cells minus association with ileal epithelium. Paired 95% bootstrap intervals preserve the two measurements from each participant. Blood source M refers to myeloid cells and T to T cells. The difference was 0.55 for M and 0.43 for T.",
        (8, 8, 3, 11),
    )
    vzero(a)
    pin(a, ["M", "T"])
    for j, k in enumerate(["MonoMac", "T"]):
        interval(
            a,
            j,
            rd("verse_gap").query('blood==@k and subset=="All"').iloc[0][["diff", "lo", "hi"]],
            [RED, BLUE][j],
        )
    a.set(xlabel="Δ Spearman ρ", xlim=(-0.08, 0.88))
    a.set_xticks([0, 0.4, 0.8])
    topnote(a, "q<0.002")
    p.legs[-1][-1] += (
        " Both comparisons have q < 0.002 by centered, paired bootstrap tests with BH across four comparisons."
    )
    heat_verse(p, r[3])
    r = panelrow(48, 47, [45, 43, 47, 48])
    for i, (k, t, lab0) in enumerate(
        [("PF016", "IL1R2 family", "MonoMac"), ("PF021", "GADD45B family", "T")]
    ):
        a = add(
            p,
            r[i],
            t,
            "verse_folds",
            "Blood and ileum scores in "
            + ("monocytes and macrophages" if not i else "T cells")
            + " for "
            + k
            + ". The two sites are correlated after depth and inflammation adjustment. Points show unadjusted donor scores."
            + inf
            + COM,
        )
        scatterp(
            a,
            W[k + "_" + lab0 + "_blood"],
            W[k + "_" + lab0 + "_ileum"],
            col,
            "Blood score",
            "Ileal score",
            0.1,
        )
    a = add(
        p,
        r[2],
        "Ileal PF030",
        "verse_folds",
        "Epithelial PF030 scores for uninflamed (U) and inflamed (I) ileum. Dots represent donors. Violins show kernels and bars mark medians. The adjusted comparison conditions on both corresponding blood scores. The coefficient was −0.78 SD with BH q = 0.026."
        + COM,
        (12, 8, 3, 8),
    )
    for j, h in enumerate(["uninflamed", "inflamed"]):
        violin(a, j, W.query("status==@h").PF030_Epithelial_ileum, [BLUE, RED][j])
    a.set_xticks([0, 1], ["U", "I"])
    a.set_ylabel("Epithelial score")
    topnote(a, "q=0.026")
    a = add(
        p,
        r[3],
        "Blood adjusted",
        "verse_differences",
        "Difference between inflamed and uninflamed ileal epithelium, accounting for paired blood myeloid and T cell scores, cell number, depth and project combination. HC3 95% intervals. Both selected families had BH q = 0.026. Labels indicate atlas programs, not single genes."
        + COM,
        (15, 8, 3, 11),
    )
    q = (
        grab("verse_differences")
        .query('site=="Epithelial_ileum" and adjusted')
        .set_index("program")
    )
    pin(a, ["PF030", "PF034"])
    vzero(a)
    for i, k in enumerate(["PF030", "PF034"]):
        interval(a, i, q.loc[k, ["beta", "lo", "hi"]], BLUE)
    a.set(xlim=(-1.45, 0.1), xlabel="Δ score (SD)")
    a.set_xticks([-1.2, -0.6, 0])
    topnote(a, "q=0.026")
    r = panelrow(95, 57, [54, 68, 61])
    a = add(
        p,
        r[0],
        "Tissue after IPSS",
        "ibdome_shared",
        "Each point gives one atlas family’s adjusted histology association. Red highlights ten same-direction families with joint BH q < 0.05. PF030 also has a strong inverse association in CD alone."
        + ips
        + adjust
        + mdl,
        (13, 8, 4, 11),
    )
    hzero(a)
    vzero(a)
    a.scatter(
        Z.beta_CD, Z.beta_UC, c=np.where(Z.q_adj < 0.05, RED, BLUE), s=17, ec="white", lw=0.35
    )
    a.set(xlim=(-0.83, 0.81), ylim=(-0.85, 0.83), xlabel="CD slope", ylabel="UC slope")
    for k, x, y in [("PF030", -0.57, -0.78), ("PF003", -0.51, 0.71), ("PF007", 0.4, 0.13)]:
        v = Z[Z.feature == k].iloc[0]
        a.annotate(
            k,
            xy=(v.beta_CD, v.beta_UC),
            xytext=(x, y),
            arrowprops=dict(arrowstyle="-", lw=0.6, color="black"),
        )
    key(a, ["q<0.05"], [RED], loc="lower right")
    coh(p, r[1], True)
    coh(p, r[2], False)
    r = panelrow(152, 48, [45, 46, 46, 46])
    cond = " The models include serum IPSS, age, sex, resection, center, ileal sampling, three tissue immune scores (PF004, PF009 and PF011) and marker expression (PTPRC, EPCAM and CD68). These are proxies for composition. Shared genes with these covariates and four Y-linked markers were omitted from tested programs. Histology scores measure overall activity."
    for j, (dx, k) in enumerate([("CD", "PF030"), ("UC", "PF019")]):
        q = grab("conditional_points").query("dx==@dx and program==@k")
        c = grab("conditional_main").query("dx==@dx and program==@k").iloc[0]
        ax = add(
            p,
            r[j],
            dx + " " + names[k],
            "conditional_points",
            f"{dx} partial regression for {k}, with {len(q)} participants. Standardized HC3 slope {c.beta:.3f}, 95% CI {c.lo:.3f} to {c.hi:.3f}. BH across 66 diagnosis and program combinations. Line shows an ordinary fit to residuals."
            + cond,
            (12, 8, 3, 10.6),
        )
        line(ax, q.x, q.y)
        ax.scatter(q.x, q.y, c=DC[j], s=10, edgecolor="white", lw=0.25)
        ax.set(xlabel=k + " residual", ylabel="Histology (SD)")
        lab(ax)
        topnote(ax, "β " + f2(c.beta) + "  " + pnum(c.q, "q"), 0.25)
    meta = grab("conditional_meta_main").query("q<.05")
    ax = add(
        p,
        r[2],
        "Pooled slopes",
        "conditional_meta_main",
        "Inverse-variance means of standardized CD and UC slopes with 95% t intervals, using the smaller residual degrees of freedom. The four selected scores meet BH q < 0.012 over 33 programs. A pooled effect does not establish separate significance in both diagnoses."
        + cond,
        (16, 8, 2.7, 10.6),
    )
    vzero(ax)
    pin(ax, keys(meta.program))
    for i, m in enumerate(meta.itertuples()):
        interval(ax, i, [m.beta, m.lo, m.hi], RED if m.beta > 0 else BLUE)
    ax.set(xlabel="Adjusted β")
    ax.set_xticks([-1, 0, 0.8])
    topnote(ax, "q<0.012")
    axis = " The signed score sums standardized PF003 and PF019 and subtracts PF025 and PF030, then scales the result to unit variance. It adapts to external platforms by using measured genes, at least 50% per family with at least 75% mean coverage, and standardizing each gene before averaging."
    ax = add(
        p,
        r[3],
        "External IBD",
        "external_meta",
        "Case minus reference expression in independent source blocks, with one contrast per block and equal weight per block. Individual programs required 80% coverage. The mean contrast for the combined score was 1.36 SD (95% CI 0.98 to 1.75) over 16 blocks, 1,088 case and 214 comparison units. BH across eight summaries. This comparison retains study covariates but omits immune adjustment."
        + axis,
        (15.5, 8, 3, 10.6),
    )
    vzero(ax)
    sel = ["PF019", "PF025", "PF030", "Joint"]
    pin(ax, keys(sel))
    for i, k in enumerate(sel):
        s = grab("external_meta").query('program==@k and model=="base"').iloc[0]
        interval(ax, i, [s["mean"], s.lo, s.hi], RED if s["mean"] > 0 else BLUE)
    ax.set_xlabel("Δ score (SD)")
    ax.set_xticks([-1, 0, 1])
    topnote(ax, "q<0.006")
    r = panelrow(200, 47, [45, 45, 47, 46])
    for i, (d, k) in enumerate([("CD", "PF003"), ("CD", "PF007")]):
        paired(p, r[i], d, k)
    for j, (dx, nm) in enumerate([("CD", "Ileal CD"), ("UC", "Colonic UC")]):
        s = grab("external_activity").query('dx==@dx and program=="Joint"')
        c = (
            grab("external_effects")
            .query('dx==@dx and program=="Joint" and model=="immune" and target=="active"')
            .iloc[0]
        )
        a = add(
            p,
            r[j + 2],
            nm,
            "external_activity",
            f"GSE75214 includes {c.reference} inactive (I) and {c.cases} active (A) {dx} specimens. Points show observed joint scores. The label reports the adjusted active minus inactive difference, controlling for the same three immune scores and three markers. BH covers 16 activity comparisons. Cohort also contributes to the source analysis in O. Disease and site differ together."
            + axis,
            (12, 8, 3, 8),
        )
        for b in [0, 1]:
            violin(a, b, s.loc[s.active.eq(b), "z"], [BLUE, RED][b])
        a.set_xticks([0, 1], ["Inactive", "Active"])
        a.set_ylabel("Joint score (SD)")
        topnote(a, "Δ " + f2(c.beta) + "  " + pnum(c.q, "q"), 0.23)
    writepages(p)


if __name__ == "__main__":
    F6()
