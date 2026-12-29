from common import *

GEO = "GEO GSE294965"
mnps = "Mononuclear phagocytes (MNPs) comprise macrophages, monocytes and dendritic cells."
roi = "The same field is shown in A–C. The indexed glomerular region contained the most eligible focal cells among lupus nephritis samples. Each point is a Xenium cell. "
studies = "GSE206391, GSE202011 and 11 CELLxGENE labial gland files"


def spatial():
    p = Sheet("F4", height=247)
    fam = ["PF003", "PF004", "PF011", "PF048"]
    names = ["IGHG1", "IFI44L", "S100A12", "PDPN"]
    colors = [PURPLE, RED, GOLD, TEAL]
    t = load("pf_both").set_index("family")
    w = t.loc[fam]
    a = p.ax(
        "A",
        (0, 0, 58, 53),
        "Regional shifts",
        (13, 9, 4, 12),
        "pf_both footprint families",
        studies,
        "Color marks joint q < 0.05. Mean paired changes in 25 atlas families with at least 80% of genes measured and half detected in each stratum. Skin compares 16 lesions with paired nonlesions. Glands compare the upper and lower quartiles of immune abundance within 18 Sjögren donors. Scores average log2(CPM + 1). Labels use the leading gene of each multigene family. IGHG1 denotes a mixed epithelial and immunoglobulin family.",
    )
    div0(a)
    dots(a, t.skin_mean, t.gland_mean, "#A2BACA")
    for j, (nm, c) in enumerate(zip(names, colors)):
        z = w.iloc[j]
        dots(a, [z.skin_mean], [z.gland_mean], c, 25)
        a.annotate(
            nm,
            (z.skin_mean, z.gland_mean),
            xytext=[(1.48, 1.3), (2.25, 0.77), (1.65, 0.14), (-1.04, -0.32)][j],
            arrowprops={"arrowstyle": "-", "lw": 0.55},
        )
    a.set(xlabel="Skin change", ylabel="Gland change", xlim=(-1.25, 3.65), ylim=(-0.44, 1.6))
    a.set_xticks([-1, 0, 1, 2, 3])
    a = p.ax(
        "B",
        (58, 0, 61, 53),
        "Joint hits",
        (18, 14, 4, 12),
        "pf_both pf_paired",
        studies,
        "In row order q = 0.0252, 0.0351, 0.00305 and 0.0263. Four regional signatures with BH q < 0.05 across 25 concordant and 25 opposing tests. We use the larger two-sided paired Wilcoxon P for the observed signs, setting the alternative sign pattern to 1. Confidence intervals use the paired mean and a t reference. PF003, PF004 and PF011 increased in both contrasts. The lymphatic endothelial-associated family PF048 showed opposite changes.",
    )
    for j, (site, c) in enumerate([("skin", RED), ("gland", TEAL)]):
        y = np.arange(4)[::-1] + 0.15 * (1 - 2 * j)
        a.hlines(y, w[site + "_lo"], w[site + "_hi"], color=c)
        dots(a, w[site + "_mean"], y, c)
    div0(a, "x")
    a.set_yticks(np.arange(4)[::-1], names)
    a.set_xlabel("Mean difference")
    key(a, [("Skin", RED), ("Gland", TEAL)], y=1.015)
    a = p.ax(
        "C",
        (119, 0, 64, 53),
        "Regions",
        (19, 9, 13, 8),
        "pf_paired pf_both regional_stats",
        studies,
        "Paired mean changes in the four joint hits and four other families with tissue-specific evidence. P1 and P2 denote psoriasis in two studies, AD atopic dermatitis, PsA psoriatic arthritis, and SS Sjögren glands. Color limits are ±2. The PI3 score exceeds 2 in three skin groups. Asterisks next to family names denote the corresponding SS comparison with BH q < 0.05 over 125 region and family tests. Only SS passed the stratum-specific test.",
    )
    v = (
        load("pf_paired")
        .pivot_table("delta", "family", "cohort")
        .loc[fam + ["PF007", "PF006", "PF014", "PF009"], ["PsO-1", "PsO-2", "AD", "PsA", "SS"]]
    )
    sel = load("regional_stats").query('cohort=="SS" and q<.05').family.to_list()
    heat(
        a,
        v,
        ["P1", "P2", "AD", "PsA", "SS"],
        [nm + ("*" if k in sel else "") for k, nm in t.loc[v.index].lead.items()],
        2,
    )
    m = load("spot_maps")
    for i, (sec, heading) in enumerate(
        [("P16357_1048", "Psoriasis skin"), ("381f13c8d358279e", "Labial gland")]
    ):
        top = 54 + i * 42
        z = m[m.sec == sec]
        from scipy.spatial import cKDTree
        from scipy.sparse.csgraph import connected_components

        tree = cKDTree(z[["x", "y"]])
        ad = tree.sparse_distance_matrix(tree, 2.01, output_type="coo_matrix")
        ad.data[:] = 1
        size, cl = connected_components(ad)
        keep = cl == np.bincount(cl).argmax()
        sm = ad @ z[fam].values / np.asarray(ad.sum(axis=1))
        z = z.copy()
        z[fam] = sm
        z = z[keep]
        a = p.ax(
            "DE"[i],
            (0, top, 183, 42),
            heading,
            (1, 11, 141, 1),
            "spot_maps autocorr autocorr_test",
            studies,
            "The largest eligible "
            + ["lesional section in GSE206391", "labial gland section"][i]
            + " by spot count. The largest contiguous region is colored by standardized local mean residuals, averaging each spot and its adjacent array neighbors for display only. Genes shared across the four families were removed before scoring each spot using log2(1 + counts per 10,000). Scores were adjusted for log depth and log gene count. Values clip at ±2 SD. Labels give group-level q for spatial clustering across donors, as in F.",
        )
        for j, (nm, k) in enumerate(zip(names, fam)):
            b = a if not j else p.sub((1 + 42 * j, top + 11, 41, 30))
            x, y = z.x, z.y
            if y.max() - y.min() > x.max() - x.min():
                x, y = y, -x
            re = (z[k] - z[k].mean()) / z[k].std()
            im = b.scatter(x, -y, c=re, cmap=DIV, vmin=-2, vmax=2, s=6 if i == 0 else 17, lw=0)
            b.set_aspect("equal")
            b.axis("off")
            q = (
                load("autocorr_test")
                .set_index(["group", "family"])
                .loc[("Gland" if i else "lesion", k), "q"]
            )
            b.set_title(
                nm + "  " + ("q < 0.001" if q < 0.001 else "q = %.3f" % q), fontsize=9, pad=1.5
            )
        bar(b, im, [-2, 0, 2])
    a = p.ax(
        "F",
        (0, 138, 57, 51),
        "Clustering",
        (18, 14, 4, 12),
        "autocorr autocorr_test",
        studies,
        "Six-neighbor Moran’s I of residuals for each donor averaged over replicate sections. Bars show mean and 95% t intervals. All four signatures clustered within lesions (seven donors) and glands (18 donors). BH q < 0.05 across 12 post-selection signed-rank tests including nonlesions.",
    )
    v = load("autocorr_test")
    for j, (group, c) in enumerate([("lesion", RED), ("Gland", TEAL)]):
        zz = v[v.group == group].set_index("family").loc[fam]
        forest(a, np.arange(4)[::-1] + 0.155 * (1 - 2 * j), zz, c, "I")
    a.set_yticks(np.arange(4)[::-1], names)
    a.set_xlabel("Moran’s I")
    div0(a, "x")
    key(a, [("Skin", RED), ("Gland", TEAL)])
    a = p.ax(
        "G",
        (57, 138, 64, 51),
        "Bulk shifts (SD)",
        (23, 13, 4, 12),
        "transfers_joint transfers",
        "226 bulk studies",
        "Ten contexts with two-source support for both PF004 and PF011. Points are mean standardized case effects over source groups. Each group contributes its largest eligible design. The second smallest one-sided P per direction is multiplied by sources minus one, with a factor of two for direction. BH correction spans 1,301 tests.",
    )
    z = (
        load("transfers_joint")
        .query('q<.05 and family in ("PF004","PF011")')
        .pivot(index=["dx", "site"], columns="family", values="mean")
        .dropna()
    )
    labels = [
        "SLE blood",
        "SSc blood",
        "SSc skin",
        "CD colon",
        "CD ileum",
        "UC colon",
        "UC gut",
        "PsO skin",
        "AD skin",
        "Sepsis",
    ]
    assert list(z.index) == [
        (1.02, "Blood"),
        (1.05, "Blood"),
        (1.05, "Skin"),
        (2.01, "Colon"),
        (2.01, "Ileum"),
        (2.02, "Colon"),
        (2.02, "Intestine_unspecified"),
        (6.01, "Skin"),
        (6.02, "Skin"),
        (9.01, "Blood"),
    ]
    a.remove()
    a = p.sub((80, 151, 37, 32.5))
    y = np.arange(10)[::-1]
    a.hlines(y, z.PF004, z.PF011, color=INK, lw=0.7)
    dots(a, z.PF004, y, RED, 13)
    dots(a, z.PF011, y, GOLD, 13)
    a.set_yticks(y, labels)
    a.set_ylim(-0.55, 9.55)
    a.set_xticks([0.5, 1, 1.5])
    key(a, [("IFI44L", RED), ("S100A12", GOLD)], x=0.38, y=1.025)
    a = p.ax(
        "H",
        (121, 138, 62, 51),
        "PDPN family",
        (13, 9, 4, 12),
        "pf_paired spatial_scores pf_both",
        studies,
        "The q value compares the paired skin and gland direction pattern, as in B. PF048 includes PROX1 and LYVE1. Across all 258 atlas clusters its highest mean score occurs in CCL21+ lymphatic endothelium (60,780 profiles). Dots show donor differences. The direction differs between the lesion contrast and the gland contrast, which uses immune abundance to define the two regions. The analyses address tissue expression and do not count lymphatic vessels.",
    )
    v = load("pf_paired").query('family=="PF048"')
    strip(
        a,
        [v[v.cohort == g].delta for g in ["PsO-1", "PsO-2", "AD", "PsA", "SS"]],
        [RED, RED, GOLD, PURPLE, TEAL],
        ["P1", "P2", "AD", "PsA", "SS"],
        "Paired Δ",
        12,
    )
    div0(a, "y")
    u = load("joint_edges").query("q<0.05").sort_values("q")
    tri = ["PF014", "PF019", "PF048"]
    assert set(u.f1) | set(u.f2) == set(tri) and len(u) == 3 and set(u.group) == {"Gland"}
    a = p.ax(
        "I",
        (0, 189, 62, 58),
        "Gland adjacency",
        (1, 7, 1, 1),
        "joint_edges edge_tests neighbor_by_subject neighbor_by_section disjoint",
        "18 gland donors and 119 bulk source groups",
        "Each node represents a disjoint gene set. COL1A2, MMP9 and PDPN are the first retained genes in PF014, PF019 and PF048. Edge labels show mean correlation across adjacent spots and the joint q. Directed grid edges were counted both ways with no smoothing. The joint test takes the largest two-sided signed-rank P across donors, case bulk source groups and reference bulk source groups. Discordant signs were assigned P = 1. BH over 656 eligible pairs by spatial setting identified three edges in glands. Cellular mixtures can generate local correlations.",
    )
    a.axis("off")
    a.set(xlim=(0, 1), ylim=(0, 1))
    pos = {"PF014": (0.50, 0.81), "PF019": (0.15, 0.24), "PF048": (0.85, 0.24)}
    for e in u.itertuples():
        x, y = np.asarray([pos[e.f1], pos[e.f2]]).T
        a.plot(x, y, c=BLUE, lw=1 + 28 * e.r, alpha=0.82, solid_capstyle="round")
        x0, y0 = (
            ((x.mean() - 0.10, 0.55) if e.f2 == "PF019" else (x.mean() + 0.10, 0.55))
            if e.f1 == "PF014"
            else (0.5, 0.25)
        )
        a.text(
            x0,
            y0,
            "r = %.3f\nq = %.3f" % (e.r, e.q),
            ha="center",
            va="center",
            bbox=dict(fc="white", ec="none", pad=0.4),
        )
    for k, nm, c in zip(tri, ["COL1A2", "MMP9", "PDPN"], [PURPLE, PURPLE, TEAL]):
        x, y = pos[k]
        dots(a, x, y, c, 155)
        a.text(
            x,
            y + (0.103 if k == "PF014" else -0.107),
            nm + " " + k[2:] if k == "PF014" else nm + "\n" + k[2:],
            ha="center",
            va="center",
            weight="bold",
        )
    a = p.ax(
        "J",
        (62, 189, 60, 58),
        "Bulk coupling",
        (26, 15, 4, 13),
        "coordination joint_edges disjoint bulk_edges",
        "119 bulk source groups",
        "Average correlations with 95% t intervals across source groups, for the three pairs from I. Each source contributes its largest eligible contrast, with at least eight units per arm. Correlations use disjoint signatures adjusted for available covariates separately by arm. Labels indicate the original family IDs without the PF prefix. PF014 with PF019 and PF019 with PF048 each use 41 source groups. PF014 with PF048 uses 98. Both arms show positive correlations. No difference in correlation survived separate BH testing of 276 Fisher z shifts.",
    )
    v = load("coordination")
    for j, (g, c) in enumerate([("case", RED), ("ref", BLUE)]):
        q = u[["f1", "f2"]].merge(v[v.group == g])
        forest(a, np.arange(3)[::-1] + 0.15 * (1 - 2 * j), q, c, "estimate")
    a.set_yticks([2, 1, 0], ["014 / 019", "019 / 048", "014 / 048"])
    a.set_xlabel("Correlation")
    a.set_xlim(0.28, 0.69)
    a.set_xticks([0.3, 0.4, 0.5, 0.6])
    key(a, [("Case", RED), ("Ref.", BLUE)], x=0.32)
    a = p.ax(
        "K",
        (122, 189, 61, 58),
        "Atlas scores",
        (25, 10, 13, 13),
        "edge_profiles families",
        "reference atlas named atlas",
        "Mean full-family scores in the three highest-scoring clusters per family with at least 10,000 profiles. PI16+ fibroblasts appear as two distinct clusters. F, E and N denote fibroblast, endothelial and neuronal clusters. The two fibroblast-associated programs and one lymphatic endothelial program are localized using the untrimmed family genes. The spatial and bulk tests in I and J use disjoint genes.",
    )
    z = load("edge_profiles").query("signature in @tri and profiles>=10000")
    top = z.sort_values("mean_score", ascending=False).groupby("signature").head(3)
    v = z.pivot(index="cluster", columns="signature", values="mean_score").loc[
        top.cluster.unique(), tri
    ]
    nm = ["WNT2B F", "PI16 F.06", "PI16 F.01", "CCL21 E", "RELN N", "NPNT F", "STAB2 E"]
    assert list(v.index) == [
        "Fibroblast.05",
        "Fibroblast.06",
        "Fibroblast.01",
        "Endothelial.07",
        "Neuron.09",
        "Fibroblast.15",
        "Endothelial.13",
    ]
    heat(a, v, ["014", "019", "048"], nm, 1.3, POS, m=0, nt=2)
    note(p, "A", "q < 0.05")
    note(p, "C", "* SS q < 0.05")
    note(p, "B", "q = 0.003–0.035")
    note(p, "F", "q < 0.03")
    note(p, "G", "q < 0.05")
    note(p, "H", "q = 0.026")
    note(p, "D", "Moran’s I across 7 skin donors", side=-5)
    note(p, "E", "Moran’s I across 18 gland donors", side=-5)
    note(p, "J", "q < 0.001")
    p.save()


if __name__ == "__main__":
    spatial()
