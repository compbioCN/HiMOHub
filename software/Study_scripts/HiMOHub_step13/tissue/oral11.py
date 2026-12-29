from common import *

oral = "CELLxGENE 9fcb0b73-c734-40a5-be9c-ace7eea401c9"


def mouth():
    p = Sheet("S8", height=246)
    a = p.ax(
        "A",
        (0, 0, 63, 59),
        "CXCL8 family",
        (24, 9, 5, 12),
        "transfers_joint transfers",
        "RNA arrays and RNA-seq",
        "PF001, a 30-gene atlas family, across all disease and tissue contrasts meeting two-source replication at BH q < 0.05. Bars show equal-source means. Gut denotes unspecified intestine. IgAN refers to tubulointerstitial specimens in IgA nephropathy.",
    )
    t = load("transfers_joint").query('family=="PF001" and q<.05').copy()
    assert np.allclose(t.dx, [1.02, 2.01, 2.01, 2.02, 2.02, 2.06, 6.01, 7.01, 8.01, 9.01, 9.01])
    t["lab"] = [
        "SLE blood",
        "CD colon",
        "CD ileum",
        "UC colon",
        "UC gut",
        "MASH liver",
        "PsO skin",
        "IgAN",
        "PD gingiva",
        "Sepsis blood",
        "Sepsis PBMC",
    ]
    t = t.sort_values("mean")
    y = np.arange(len(t))
    a.barh(
        y,
        t["mean"],
        height=0.64,
        color=np.where(t.dx == 8.01, PURPLE, np.where(t["mean"] > 0, RED, BLUE)),
    )
    a.set_yticks(y, t.lab)
    a.set_xlabel("Mean effect (SD)")
    a.set_ylim(-0.5, 10.5)
    div0(a, "x")
    a = p.ax(
        "B",
        (63, 0, 62, 59),
        "Gingival PF001",
        (20, 10, 4, 12),
        "transfers transfers_joint",
        "Five GEO studies",
        "PF001 expression in periodontitis versus study controls, with HC3 95% intervals. Five sources, 38 case and 39 reference samples. Mean +0.94 SD. Two-source q = 0.033. The largest eligible contrast within source was retained. Equal sample counts in GSE223328 were resolved by contrast index.",
    )
    t = (
        load("transfers")
        .query('family=="PF001" and site=="Gingiva" and dx==8.01 and in_model')
        .sort_values("effect")
    )
    y = np.arange(len(t))
    forest(a, y, t, PURPLE)
    a.set_yticks(y, t.project.str.replace("GEO/GSE", ""))
    a.set_xlabel("PD effect (SD)")
    div0(a, "x")
    a.set_xlim(-1.65, 3.15)
    a = p.ax(
        "C",
        (125, 0, 58, 59),
        "RNA sources",
        (17, 14, 4, 12),
        "gingiva_parts oral_parts_test",
        oral,
        "Contributions of within-lineage expression to the total gingival changes in CXCL8 and IL1B, both members of PF001. Each change uses a mean RNA-share weight in the symmetric decomposition. Epithelium contributes +21.3 CXCL8 and +7.95 IL1B CPM. Both contributions have q = 0.00251 over 1,710 cell-type terms by 19,999 within-study donor permutations. MNP comprises monocytes and macrophages. Neut denotes neutrophils.",
    )
    z = load("gingiva_parts").pivot(index="term", columns="gene", values="effect")
    ls = ["MonoMac", "Neutrophil", "DC", "Epithelial", "Fibroblast", "Mural", "Endothelial"]
    y = np.arange(len(ls))[::-1]
    for i, (g, c) in enumerate([("CXCL8", RED), ("IL1B", GOLD)]):
        a.barh(y + 0.18 * (1 - 2 * i), z.loc[[x + "_state" for x in ls], g], height=0.31, color=c)
    a.set_yticks(y, ["MNP", "Neut", "DC", "Epi", "Fibro", "Mural", "Endo"])
    a.set_xlabel("Within Δ CPM")
    a.set_xticks([0, 60, 120])
    key(a, [("CXCL8", RED), ("IL1B", GOLD)], x=0.43, space=0.48)
    a = p.ax(
        "D",
        (0, 59, 49, 62),
        "CLU split",
        (16, 14, 4, 13),
        "gingiva_parts oral_parts_test",
        oral,
        "RNA composition and within-lineage contributions to the difference in CLU abundance. Endothelial expression alone contributed −275 CPM to a total of −580 CPM. Bars use the six largest absolute contributions summed across terms. The within-endothelial term has q = 0.014 using the same procedure as C.",
    )
    group = z.loc[z.index.str.endswith("_mix"), "CLU"].index.str.replace("_mix", "")
    b = pd.DataFrame(
        {k: [z.loc[l + "_" + k, "CLU"] for l in group] for k in ["mix", "state"]}, index=group
    )
    b = b.loc[b.abs().sum(1).nlargest(6).index]
    y = np.arange(6)[::-1]
    for i, (k, c) in enumerate([("mix", GOLD), ("state", PURPLE)]):
        a.barh(y + 0.18 * (1 - 2 * i), b[k], color=c, height=0.32)
    a.set_yticks(
        y,
        b.index.str.replace("Endothelial", "Endo")
        .str.replace("Fibroblast", "Fibro")
        .str.replace("Epithelial", "Epi")
        .str.replace("Neutrophil", "Neut")
        .str.replace("MonoMac", "MNP"),
    )
    a.set_xlabel("Δ CPM")
    a.set_xticks([-250, 0])
    div0(a, "x")
    key(a, [("Mix", GOLD), ("Within", PURPLE)], x=0.40, space=0.48)
    a = p.ax(
        "E",
        (49, 59, 49, 62),
        "Vascular CLU",
        (17, 9, 4, 12),
        "clu_endothelial",
        oral,
        "Williams-source comparisons across named endothelial subtypes. Depth-adjusted contrasts use HC3 95% intervals. Arterial endothelial cells show the largest decrease.",
    )
    z = load("clu_endothelial").query('type=="subtype" and model=="Williams"').sort_values("effect")
    y = np.arange(3)[::-1]
    forest(a, y, z, TEAL)
    div0(a, "x")
    a.set_yticks(y, z.name.str.split("+").str[0])
    a.set_xlabel("Δ log2 CPM")
    a.set_xlim(-5, 0.2)
    a = p.ax(
        "F",
        (98, 59, 40, 62),
        "A–C gap",
        (14, 10, 4, 12),
        "vascular vascular_delta clu_endothelial",
        oral,
        "CLU contrast between GJA5+ arterial and CA4+ capillary endothelial cells in seven PD and 13 HC donors, requiring ≥20 cells and ≥10,000 counts for both subtypes. Depth-adjusted PD effect −1.97 log2 units (95% CI −3.04 to −0.89, BH q = 0.0037 across three comparisons).",
    )
    v = (
        load("vascular")
        .query("batch=='Williams'")
        .pivot(index=["donor", "arm"], columns="marker", values="expr")
        .dropna(subset=["GJA5", "CA4"])
        .reset_index()
    )
    strip(
        a,
        [w.GJA5 - w.CA4 for w in (v[v.arm == k] for k in ["control", "case"])],
        [BLUE, RED],
        ["HC", "PD"],
        "Artery − capillary",
    )
    div0(a, "y")
    a = p.ax(
        "G",
        (138, 59, 45, 62),
        "CLU",
        (15, 14, 4, 13),
        "saliva_clu",
        "PRIDE PXD007535",
        "Salivary CLU protein in aggressive and chronic periodontitis (18 and 15 participants) versus health and gingivitis (18 each). Symbols show differences on the original SRM scale with 95% intervals. Both comparisons versus health passed BH q < 0.05. Saliva and gingival RNA are separate cohorts.",
    )
    t = load("saliva_clu")
    for i, (g, c) in enumerate([("Healthy", BLUE), ("Gingivitis", GOLD)]):
        z = t[t.reference == g].set_index("case").loc[["Aggressive", "Chronic"]]
        forest(a, np.arange(2)[::-1] + 0.13 * (1 - 2 * i), z, c)
    a.set_yticks([1, 0], ["Aggr.", "Chr."])
    a.set_xlim(-4.1, 1.23)
    a.set_xticks([-4, -2, 0])
    a.set_ylim(-0.46, 1.46)
    a.set_xlabel("Δ intensity")
    div0(a, "x")
    key(a, [("HC", BLUE), ("GI", GOLD)], 0.4, 1.03, space=0.6)
    a = p.ax(
        "H",
        (0, 121, 54, 63),
        "Saliva NMR",
        (14, 10, 4, 12),
        "saliva_nmr",
        "MTBLS16284",
        "Differences in unit-range-scaled NMR intensities in 41 periodontitis versus 23 gingivitis saliva samples in pregnancy. Red denotes BH q < 0.05 across 42 analytes.",
    )
    t = load("saliva_nmr")
    dots(a, t.effect, -np.log10(t.p), np.where(t.fdr < 0.05, RED, PAL[15]), 16)
    div0(a, "x")
    a.set_xlabel("Δ intensity")
    a.set_ylabel("−log10 P")
    a.annotate(
        "Butyrate",
        (t.loc[1, "effect"], -np.log10(t.loc[1, "p"])),
        xytext=(-0.06, 4.6),
        arrowprops=dict(arrowstyle="-", lw=0.65),
    )
    a.set_ylim(-0.1, 5.6)
    a = p.ax(
        "I",
        (54, 121, 68, 63),
        "Saliva metabolites",
        (28, 10, 4, 13),
        "saliva_nmr",
        "MTBLS16284",
        "Seven highest ranking NMR associations by adjusted P from H with 95% pointwise intervals. Propionate, isovalerate and butyrate increased in periodontitis.",
    )
    z = t.sort_values("fdr").head(7)
    y = np.arange(len(z))[::-1]
    forest(a, y, z, TEAL)
    a.set_yticks(
        y,
        z.feature.replace(
            {
                "Butyric acid": "Butyrate",
                "Isovaleric acid": "Isovalerate",
                "Propionic acid": "Propionate",
            }
        ),
    )
    a.set_xlabel("Δ intensity")
    a.set_xlim(-0.015, 0.295)
    div0(a, "x")
    a.set_xticks([0, 0.1, 0.2])
    a.set_ylim(-0.48, len(z) - 0.52)
    a = p.ax(
        "J",
        (122, 121, 61, 63),
        "Gingival lipids",
        (16, 14, 4, 13),
        "gingiva_lipids",
        "MTBLS4684",
        "Mean percentile differences between 32 cases and 32 controls for eight lipid classes. Centering reveals relative enrichment of DG and PE and relative depletion of TG at BH q < 0.05. PE P denotes plasmalogens. Asterisks indicate centered q below 0.03.",
    )
    t = load("gingiva_lipids")
    names = t[t.run == "equal_label"].sort_values("effect").category
    y = np.arange(len(names))
    div0(a, "x")
    for i, (g, c) in enumerate([("equal_label", BLUE), ("centered", RED)]):
        z = t[t.run == g].set_index("category").loc[names]
        a.hlines(y + 0.11 * (1 - 2 * i), 0, z.effect, color=c, lw=0.75)
        dots(a, z.effect, y + 0.11 * (1 - 2 * i), c, 14)
    a.set_yticks(y, [s.replace("_", " ") + ("*" if z.loc[s, "q"] < 0.03 else "") for s in names])
    a.set_xlim(-14, 14)
    a.set_xticks([-10, 0, 10])
    a.set_xlabel("Δ percentile (pp)")
    key(a, [("Label", BLUE), ("Centered", RED)], 0.4, 1.025, space=0.65)
    a = p.ax(
        "K",
        (0, 184, 49, 62),
        "Plaque shifts",
        (15, 10, 4, 13),
        "oral_microbes",
        "GSE32159",
        "HOMIM case–control differences in 452 bacterial probes across 602 samples. Color highlights probes with rank-based BH q < 0.05. Donor identity was not resolved.",
    )
    t = load("oral_microbes")
    div0(a)
    for ok, c in [(False, LIGHT), (True, TEAL)]:
        z = t[(t.fdr < 0.05) == ok]
        a.scatter(z.universal_log2, z.rank_difference, color=c, s=7, lw=0, alpha=0.85)
    a.set_xlabel("16S log2 FC")
    a.set_ylabel("Δ rank (pp)")
    a = p.ax(
        "L",
        (49, 184, 57, 62),
        "Plaque taxa",
        (28, 10, 4, 13),
        "oral_microbes",
        "GSE32159",
        "The four most increased and four most depleted probes by rank in K. Labels abbreviate reported microbial target names. Distinct Actinomyces and other probes can share sequence specificity.",
    )
    z = pd.concat([t.nsmallest(4, "rank_difference"), t.nlargest(4, "rank_difference").iloc[::-1]])
    labels = [
        "C. hominis",
        "A. EP053",
        "A. AP064",
        "H. para.",
        "E. saphenum",
        "S. S3",
        "P. gingivalis",
        "S. GAA14",
    ]
    a.barh(np.arange(8), z.rank_difference, color=[BLUE] * 4 + [RED] * 4, height=0.7)
    a.set_yticks(np.arange(8), labels)
    a.set_xlabel("Δ rank (pp)")
    a.set_xticks([-25, 0, 25])
    div0(a, "x")
    for j, (name, measure) in enumerate(
        [("Richness", "Chao-1 bc alpha diversity"), ("Diversity", "Shannon alpha diversity")]
    ):
        a = p.ax(
            "MN"[j],
            (106 + 39 * j, 184, 39 - j, 62),
            "ITS1",
            (14, 10, 4, 13),
            "oral_fungi_samples oral_fungi",
            "PMC10109505",
            "Oral thrush (OT) versus healthy (HC) rinse samples. ITS1 at 43,754 reads. The 16 OT and seven HC samples were compared by exact permutation over 245,157 assignments. BH q < 0.002 for both indices.",
        )
        v = load("oral_fungi_samples")
        strip(
            a,
            [v[v.arm == g][measure] for g in ["HC", "OT"]],
            [BLUE, RED],
            ["HC", "OT"],
            ["Chao1", "Shannon"][j],
            sz=16,
        )
    note(p, "A", "q < 0.05")
    note(p, "B", "q = 0.033")
    note(p, "C", "Epi q = 0.0025")
    note(p, "D", "Endo q = 0.014")
    note(p, "E", "q < 0.007")
    note(p, "F", "q = 0.0037")
    note(p, "G", "HC q < 0.002")
    note(p, "H", "q < 0.05")
    note(p, "I", "q < 0.011")
    note(p, "J", "* q < 0.03")
    note(p, "K", "q < 0.05")
    note(p, "L", "q < 0.0001")
    note(p, "M", "P = 0.0017")
    note(p, "N", "P < 0.001")
    p.save()


if __name__ == "__main__":
    mouth()
