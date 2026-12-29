from art14 import *
from matplotlib.colors import LinearSegmentedColormap as Cmap
import art14, collections, re

art14.Cmap = Cmap
dest = Path(__file__).resolve().parent


def write(df, n):
    df.to_csv(dest / (n + ".tsv"), sep="\t", index=False)


r = json.load(open(HERE / "portal/explorer/registry.json"))
c = collections.Counter(i["assay"] for i in r["rows"])
meta = pd.read_table(
    ROOT / "program_families/atlas/foundation/all_sample_strata.tsv.gz", keep_default_na=False
)
pattern = {
    "Blood": "blood|pbmc",
    "Brain": "cortex|brain|gyrus",
    "Lung": "lung|alveol",
    "Airway": "airway|bronch",
    "Nose": "nasal|nose",
    "BAL": "^bal$",
    "Skin": "skin",
    "Ileum": "ileum|ileal",
    "Duodenum": "duoden",
    "Small bowel": "small intestine|0002108",
    "Colon": "colon|caecum|0000059",
    "Rectum": "rectum",
    "Intestine": "^intestine$",
    "Stomach": "stomach|pylor",
    "Esophagus": "esophagus",
    "Endometrium": "endometrium",
    "Kidney": "kidney",
    "CSF": "csf",
    "Adipose": "adipose",
    "Liver": "liver",
    "Artery": "artery",
    "Heart": "heart",
    "Synovium": "synovium|synovial membrane",
    "Joint fluid": "synov.*fluid",
    "Cartilage": "cartilage|enthesis",
    "Gingiva": "gingiva|periodontal",
    "Oral mucosa": "oral_mucosa|buccal",
    "Glands": "salivary|labial",
    "Dental pulp": "dental",
    "Peritoneum": "peritoneum",
    "Ovary": "ovary",
    "Lymph node": "lymph node",
    "Marrow": "bone marrow",
    "No site": "^$",
}


def group(t):
    hit = [k for k, v in pattern.items() if re.search(v, t, re.I)]
    assert len(hit) == 1, (t, hit)
    return hit[0]


meta["site14"] = meta.tissue.map({t: group(t) for t in meta.tissue.unique()})
s = meta.groupby(["site14", "tissue", "modality"], as_index=False).n.sum()
write(s, "tissue_key")
z = s.pivot_table(index="site14", columns="modality", values="n", aggfunc="sum", fill_value=0)
z["profiles"] = z.sum(axis=1)
z = z.join(
    meta.groupby("site14").agg(projects=("project", "nunique"), sources=("block", "nunique"))
).sort_values("profiles", ascending=False)
z = pd.concat([z.drop("No site"), z.loc[["No site"]]])
write(z.reset_index(), "specimens")
assert z.profiles.sum() == 23031807 and len(z) == 34
print(z.sum().to_dict(), len(s.tissue.unique()) - 1)
groups = [
    (
        "Transcriptomics",
        BLUE,
        ["sc/snRNA", "Bulk RNA", "Microarray", "Small RNA", "Targeted RNA", "Other ncRNA"],
    ),
    ("Spatial biology", TEAL, ["Spatial RNA", "Spatial protein", "Histology"]),
    ("Proteins", PURPLE, ["Proteomics", "Protein panel", "CITE / AbSeq", "Flow", "CyTOF"]),
    ("Immune receptors", RED, ["TCR / BCR"]),
    ("Epigenomics", "#9981bc", ["DNA methylation", "ATAC", "ChIP"]),
    ("Genetics", "#c57c34", ["GWAS", "eQTL", "pQTL"]),
    ("Metabolites", "#519676", ["Metabolomics", "Lipidomics"]),
    ("Microbiota", "#557ba3", ["16S", "HOMIM"]),
]
ass = pd.DataFrame(
    [(g, l, c[l]) for g, col, lab in groups for l in lab], columns=["class", "assay", "entries"]
)
write(ass, "assays")
assert sum(ass.entries) == 3151


def glyph(a, i, x, y, col):
    def line(u, v, **kw):
        a.plot(x + np.array(u), y + np.array(v), color=col, solid_capstyle="round", **kw)

    def dot(u, v, r=1, f="white"):
        a.add_patch(Ellipse((x + u, y + v), r * 2, r * 2, facecolor=f, edgecolor=col, lw=0.8))

    u = np.linspace(-4, 4, 56)
    if i in (0, 5):
        v = np.sin(1.2 * u) * 1.7
        line(u, v)
        if i == 5:
            line(u, -v)
        for j in range(1, 55, 6):
            line([u[j]] * 2, [v[j], -v[j] if i == 5 else v[j] + 1.4], lw=0.6)
    if i == 1:
        for n in range(3):
            for j in range(3):
                dot(
                    -2.8 + 2.4 * j + 1.1 * (n % 2),
                    2.3 * (n - 1),
                    1,
                    col if (n + j) % 3 else "white",
                )
    if i in (2, 3):
        if i == 2:
            line([-3, -1, 1, 3, 0.2, -3, 2.3, 3.4], [1, -2, 2, -2, -3, -1, 3, 1])
            dot(-3, 1, 0.7, col)
            dot(3.4, 1, 0.7, col)
        else:
            for dx in [-0.42, 0.42]:
                line(np.array([-2.6, 0, 0, 0, 2.6]) + dx, [-2.7, -0.1, 3, 0, -2.7], lw=1.1)
    if i == 4:
        line(u, np.sin(u * 1.25) * 1.6, lw=0.8)
        for j in [-2.5, 0, 2.5]:
            dot(j, 0, 1.2)
    if i == 6:
        t = np.linspace(0, 2 * np.pi, 7)
        line(2.2 * np.sin(t), 2.2 * np.cos(t))
        line([1.95, 3.2], [-1, -2])
        dot(3.2, -2, 0.63, col)
        line([-1.9, -3.6], [1, 2.1])
    if i == 7:
        for dx, dy, ang in [(-1.8, -1, 30), (0.5, 1.5, -25), (2.6, -1, 80)]:
            a.add_patch(
                Ellipse(
                    (x + dx, y + dy), 3.8, 1.55, angle=ang, facecolor="white", edgecolor=col, lw=1
                )
            )


def drawd(p):
    a = p.panel("D", (116, 73, 67, 174), "3,151 assay registrations", (1, 8, 1, 0))
    a.axis("off")
    a.set(xlim=(0, 65), ylim=(167, 0))
    y = 1.8
    for i, (g, col, lab) in enumerate(groups):
        h = y + 4.32 * len(lab)
        a.plot([8, 12.4, 12.4, 15], [y, y, h, h], lw=0.72, color=col)
        glyph(a, i, 4.3, y + 1, col)
        a.text(15, y, g, va="center", weight="bold", size=9.5)
        a.text(63, y, f"{sum(c[t] for t in lab):,}", ha="right", va="center", weight="bold")
        for l in lab:
            y += 4.32
            a.plot([12.4, 16.4], [y, y], color=col, lw=0.75)
            a.scatter([16.4], [y], s=6, color=col)
            a.text(
                18.3,
                y,
                {
                    "sc/snRNA": "Single-cell / nucleus",
                    "Bulk RNA": "Bulk RNA-seq",
                    "16S": "16S rRNA",
                    "ChIP": "ChIP-seq",
                    "ATAC": "ATAC-seq",
                }.get(l, l),
                va="center",
            )
            a.text(63, y, str(c[l]), ha="right", va="center")
        y += 7.55


def drawe(p):
    a = p.panel("E", (0, 167, 116, 80), "Anatomical sampling", (1, 8, 1, 0))
    a.set(xlim=(0, 114), ylim=(77, 0))
    a.axis("off")
    for j, (lab, col) in enumerate([("Cells", TEAL), ("Nuclei", PURPLE)]):
        p.fig.text((68 + 24 * j) / p.w, 1 - 170.7 / p.h, lab, va="center")
        a.add_patch(Rectangle((62 + 24 * j, -5.6), 3.3, 2.7, color=col, lw=0, clip_on=False))
    for i, t in enumerate(z.itertuples()):
        x = 58 * (i // 17)
        y = 2.8 + 4.40 * (i % 17)
        n = t.profiles
        w = 13.3
        a.text(x, y, ("Unspecified" if t.Index == "No site" else t.Index), va="center")
        a.add_patch(Rectangle((x + 22, y - 1.25), w * t.cell / n, 2.5, color=TEAL, lw=0))
        a.add_patch(
            Rectangle(
                (x + 22 + w * t.cell / n, y - 1.25), w * t.nucleus / n, 2.5, color=PURPLE, lw=0
            )
        )
        a.text(x + 55, y, f"{n:,}", ha="right", va="center")


def compose():
    p = Page("F1", 247)
    tot = z.profiles.to_dict()
    tot.update(
        Oral=tot["Gingiva"] + tot["Oral mucosa"] + tot["Dental pulp"],
        Joint=tot["Synovium"] + tot["Joint fluid"] + tot["Cartilage"],
        Lung=tot["Lung"] + tot["Airway"],
    )
    a = p.panel("A", (0, 0, 89, 73), "260 projects across 240 source groups", (1, 6, 1, 0))
    anatomical(a, {k: f"{v:,}" for k, v in tot.items()})
    a = p.panel("B", (89, 0, 94, 73), "18,770,949 cells and 4,260,858 nuclei", (1, 6, 0, 0))
    wheel(a, pd.read_table(HERE / "portal/derived/clusters.tsv"))
    if (dest / "cellmap.py").exists():
        from cellmap import draw_map

        draw_map(p, (0, 73, 116, 93))
    else:
        p.panel("C", (0, 73, 116, 93)).axis("off")
    drawd(p)
    drawe(p)
    p.save()


if __name__ == "__main__":
    compose()
