from art import *
from draw import *


def sites():
    x = read(P / "all_sample_strata.tsv.gz")
    x["site"] = ""
    for k, r in {
        "Brain": "cortex|brain|gyrus",
        "Blood": "blood|pbmc",
        "Joint": "synov|cartilage|enthesis",
        "Lung": "lung|alveol|airway|bronch",
        "Skin": "skin",
        "Nose": "nose|nasal",
        "Oral": "gingiva|oral_mucosa|buccal|periodontal|dental",
        "Glands": "labial|salivary",
        "Liver": "liver",
        "Heart": "heart",
        "Stomach": "stomach|pylor",
        "Colon": "colon",
        "Kidney": "kidney",
        "Ileum": "ileum|ileal",
        "Endometrium": "endometrium",
        "Fat": "adipose",
        "Artery": "artery",
        "CSF": "csf",
        "Rectum": "rectum",
        "BAL": "^bal$",
        "Duodenum": "duoden",
        "Intestine": "intestine",
    }.items():
        x.loc[x.tissue.str.contains(r, case=False), "site"] = k
    assert x.n.sum() == 23031807
    z = (
        x.groupby("site")
        .agg(profiles=("n", "sum"), sources=("block", "nunique"), projects=("project", "nunique"))
        .sort_values("profiles", ascending=False)
    )
    save(x.groupby(["site", "tissue", "modality"], as_index=False).n.sum(), "sites.tsv")
    save(z.reset_index(), "site_counts.tsv")
    return x, z


from maps12 import *


def wheel(a, d):
    a.set_aspect("equal")
    a.set(xlim=(0, 94), ylim=(0, 67))
    a.axis("off")
    center = (31, 34)
    n = 0
    step = 360 / (258 + 1.25 * 33)
    order = d.groupby("lineage").n.sum().sort_values(ascending=False)
    ramp = Cmap.from_list("ramp", [BLUE, "#EADBED", PURPLE])
    for i, label in enumerate(order.index):
        t = d[d.lineage == label].sort_values("n", ascending=False)
        u = 90 - n * step
        c = LINE[label]
        a.add_patch(Wedge(center, 16, u - len(t) * step, u, width=3.4, color=c, lw=0))
        for j, r in enumerate(t.itertuples()):
            ang = u - j * step
            for r1, r2, co in [
                (16.6, 20, ramp(r.nucleus / r.n)),
                (20.65, 20.65 + 1.66 * max(0.3, np.log10(r.n) - 1), c),
            ]:
                a.add_patch(
                    Wedge(center, r2, ang - 0.935 * step, ang, width=r2 - r1, fc=co, ec="none")
                )
        n += len(t) + 1.25
    for dy, t in [(4.4, "258"), (0, "named"), (-4.1, "clusters")]:
        a.text(
            31,
            34 + dy,
            t,
            ha="center",
            va="center",
            size=11 if dy > 0 else 9,
            weight="bold" if dy > 0 else "normal",
        )

    def tx(y, s, b=False):
        a.text(62, y, s, ha="left", va="center", weight="bold" if b else "normal")

    tx(62, "Outer bars", True)
    tx(57.8, "Profiles per cluster")
    for i, ex in enumerate([2, 4, 6]):
        a.add_patch(Rectangle((64 + 9 * i, 47.5), 4, (ex - 1) * 1.66, color=TEAL, lw=0))
        a.text(66 + i * 9, 45, ["100", "10k", "1M"][i], ha="center", va="center")
    tx(38, "Middle ring", True)
    tx(33.8, "Nuclei (%)")
    a.imshow(np.arange(201)[None, :], cmap=ramp, extent=(62, 89, 28, 30.4), aspect="auto")
    for x, t in [(62, "0"), (75.5, "50"), (89, "100")]:
        a.text(x, 25.4, t, ha="center", va="center")
    tx(18.5, "Inner ring", True)
    tx(14, "33 cell classes")
    for i, k in enumerate(list(order.index)):
        a.add_patch(
            Rectangle((62 + (i % 11) * 2.59, 8.9 - 2.66 * (i // 11)), 2.5, 2.5, lw=0, fc=LINE[k])
        )
    a.set_aspect("equal")


def front():
    p = Page("F1", 247)
    x, z = sites()
    a = p.panel("A", (0, 0, 89, 74), "260 projects across 240 source groups", (1, 6, 1, 0))
    anatomical(a, {k: f"{v:,}" for k, v in z.profiles.items()})
    a = p.panel("B", (89, 0, 94, 74), "18,770,949 cells and 4,260,858 nuclei", (1, 6, 0, 0))
    wheel(a, tab)
    a = p.panel("C", (0, 74, 183, 114), "Integrated atlas of 23,031,807 profiles", (0, 6, 106, 44))
    im, ls = view()
    show(a, im)
    points(a, ls, 6.1)
    a = p.sub((78, 79, 105, 64))
    a.set(xlim=(0, 105), ylim=(64, 0))
    a.axis("off")
    friendly = {
        **names,
        "MonoMac": "Monocytes / macrophages",
        "Platelet": "Platelets / megakaryocytes",
        "Plasma": "Plasma cells / plasmablasts",
        "OPC": "Oligodendrocyte precursors",
    }
    for j, (k, c, xo, yo, n) in enumerate(ls):
        u = 52.4 * (j // 17)
        v = (j % 17) * 3.73 + 2
        a.scatter(u + 1.9, v, s=27, c=c, lw=0)
        a.text(u + 8, v, j + 1, weight="bold", va="center", ha="right")
        a.text(u + 9.2, v, friendly[k], va="center")
    for j, (k, t, chosen) in enumerate(
        [
            ("T", "T cells", {2: "Naive-like T", 5: "Memory CD8", 7: "Cytotoxic CD8"}),
            (
                "MonoMac",
                "Monocytes / macrophages",
                {1: "Classical\nmonocytes", 2: "Alveolar", 5: "C1QA+ Macs"},
            ),
            ("Fibroblast", "Fibroblasts", {1: "Adventitial", 3: "Inflammatory", 5: "Intestinal"}),
            (
                "Endothelial",
                "Endothelial cells",
                {2: "Capillary", 4: "Venous", 7: "Lymphatic", 8: "Arterial"},
            ),
        ]
    ):
        a = p.sub((45.75 * j + 1, 149.6, 43.75, 37.5))
        im, pts = view(k)
        show(a, im)
        a.set_title(t, pad=2.3, size=9)
        used = []
        from itertools import product

        for num, title in chosen.items():
            x1, y1 = [(x, y) for id, col, x, y, n in pts if int(id.split(".")[-1]) == num][0]
            w = max(len(txt) for txt in title.splitlines()) * 1.9 + 2
            h = 5 if "\n" not in title else 11
            _, xx, yy = min(
                ((xx - x1) ** 2 + (yy - y1) ** 2, xx, yy)
                for xx, yy in product(np.arange(w, 101 - w, 1), np.arange(h + 1, 100 - h, 1))
                if all(abs(xx - X) > w + W or abs(yy - Y) > h + H + 1 for X, Y, W, H in used)
            )
            used.append((xx, yy, w, h))
            if np.hypot(xx - x1, yy - y1) > 9:
                a.plot([xx, x1], [yy, y1], c="black", lw=0.55)
                a.scatter(x1, y1, c="black", s=6)
            a.text(
                xx,
                yy,
                title,
                va="center",
                ha="center",
                linespacing=0.95,
                path_effects=[pe.withStroke(linewidth=2, foreground="white")],
            )
    a = p.panel("D", (0, 188, 115, 59), "Multi-omics registrations", (25, 10, 2, 19))
    b = readx("coverage12.tsv").set_index("system")
    b.index = ["Cardiometab." if i == "Cardiometabolic" else i for i in b.index]
    mat(a, np.log10(1 + b), [0, np.log10(251)], seq, 67, True)
    cb(p, 77, 190, 32, seq, [0, np.log10(251)], np.log10([1, 11, 251]).tolist())
    p.fig.axes[-1].set_xticklabels(["0", "10", "250"])
    a = p.panel("E", (115, 188, 68, 59), "Donors per arm", (19, 10, 2, 19))
    r = pd.read_csv(V / "arms.tsv", sep="\t", index_col=0).rename(columns=short)
    mat(a, np.sqrt(r), [0, 16], seq, 65, True)
    cb(p, 155, 190, 22, seq, [0, 16], [0, 10, 16])
    p.fig.axes[-1].set_xticklabels(["0", "100", "256"])
    finish(
        p,
        [
            (
                "sites.tsv",
                "Named profiles in selected anatomical groups. Oral includes periodontal tissue, mucosa and pulp. Glands include salivary and labial glands. Joint includes synovial fluid, cartilage and enthesis. Source groups link related projects.",
            ),
            (
                D / "clusters.tsv",
                "Reading outwards, class colors match C. Each sector in the middle ring shows the fraction of nuclei in one named cluster. The outer bars encode cluster size on a log10 scale from a baseline of 10 profiles. Clusters are ranked by size within class.",
            ),
            (
                "map_key.tsv",
                "All named profiles contribute to the integrated embedding. Numbers mark density peaks, with leader lines for crowded regions. Four within-class embeddings show selected subtype labels. The accompanying atlas gives all 258 cluster IDs, names and counts. Macs, macrophages.",
            ),
            (
                "coverage12.tsv",
                "Registration counts for 60 disease codes across nine systems. Each record counts once per annotated system. The 3,151 registry entries represent 3,142 distinct project identifiers, including projects awaiting analysis. Colors use log10(1 + count).",
            ),
            (
                V / "arms.tsv",
                "Donors in the smaller arm of selected contrasts after requiring 20 profiles and 10,000 mapped counts per donor. Square root color scale. Blank cells have no eligible contrast. AD and PD cortex share reference donors.",
            ),
        ],
        "跨系统多组学资源与命名细胞图谱",
        "3,151 条多组学登记对应 3,142 个项目标识，涵盖 9 个系统、60 个疾病编号。260 个单细胞和单核项目归入 240 个来源组。23,031,807 条表达谱覆盖 33 个大类、258 个命名亚群，16 个疾病编号支持 477 项供者级比较。",
    )


if __name__ == "__main__":
    front()
    record("1")
