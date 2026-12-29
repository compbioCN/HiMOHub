"""Assemble V18 F1 and check the paired design against the cohort tables."""

from himofig import *
from pathlib import Path
import json, pymupdf as pdf, shutil, hashlib
import qa_pdf

D = Path(__file__).resolve().parent
W = D.parent
V = W.parent / "paired_tissues"
F = V / "output/F1"
O = W / "output/F1"
U = D / "public"
for d in (U, O, O / "panels"):
    assert not d.is_symlink()
    d.mkdir(exist_ok=True, parents=True)


def read(p):
    return pd.read_table(p)


def save(x, n):
    x.to_csv(U / (n + ".tsv"), sep="\t", index=False)


def verify():
    prof = read(V / "paired/public/profiles.tsv")
    pn = prof.query('time=="index"').set_index("study").n
    assert pn.to_dict() == {
        "Psoriasis": 60,
        "Stable COPD": 28,
        "Acute COPD": 44,
        "IBDverse CD": 64,
        "IBDome CD": 118,
        "IBDome UC": 68,
    }
    p = W.parent / "program_families/clinical/data"
    a = read(p / "index_site.tsv")
    b = read(p / "pairs.tsv")
    assert (
        a.person.nunique() == len(a) == 186
        and b.person.nunique() == len(b) == 49
        and b.person.isin(a.person).all()
    )
    m = b.merge(a[["person", "day", "dx"]], on=["person", "dx"], how="inner", validate="1:1")
    assert len(m) == 49 and m.day_x.eq(m.day_y).sum() == 46
    assert b.groupby("dx").size().to_dict() == {"CD": 28, "UC": 21}
    csf = read(V / "csf/public/paired.tsv").query('population=="MonoMac"')
    assert csf.groupby("project").n.nunique().eq(1).all()
    cn = csf.groupby("project").n.first().to_dict()
    assert cn == {"GSE194078": 9, "GSE133028": 12, "GSE138266": 5}
    # Each row is a separate study cohort. Participant overlap between accessions is unknown.
    C = [
        (
            "IBDome",
            "IBDome",
            "Crohn disease and ulcerative colitis",
            186,
            "Serum protein",
            "Gut mucosa",
            "Day",
            "Bulk RNA",
            "Histology, 49 with 2 sites",
        ),
        (
            "IBDverse",
            "IBDverse",
            "Crohn disease",
            64,
            "Blood",
            "Ileum",
            "Donor",
            "scRNA",
            "Cellular origin",
        ),
        (
            "Psoriasis",
            "E-MTAB-14509",
            "Psoriasis",
            60,
            "Whole blood",
            "Skin",
            "Visit",
            "Bulk RNA",
            "Weeks 1 and 12",
        ),
        (
            "Stable COPD",
            "GSE148877",
            "Stable COPD",
            28,
            "Whole blood",
            "Sputum",
            "Visit",
            "Microarray",
            "Days 1, 7 and 15",
        ),
        (
            "Acute COPD",
            "GSE148871",
            "COPD exacerbation",
            44,
            "Whole blood",
            "Sputum",
            "Visit",
            "Microarray",
            "Days 12, 28 and 84",
        ),
        (
            "GSE194078",
            "GSE194078",
            "CNS inflammatory demyelination",
            9,
            "PBMC",
            "CSF",
            "Donor",
            "scRNA",
            "Myeloid states",
        ),
        (
            "GSE133028",
            "GSE133028",
            "Multiple sclerosis",
            12,
            "Blood",
            "CSF",
            "Visit",
            "scRNA",
            "Myeloid states",
        ),
        (
            "GSE138266",
            "GSE138266",
            "Multiple sclerosis",
            5,
            "PBMC",
            "CSF",
            "Donor",
            "scRNA",
            "Myeloid states",
        ),
    ]
    df = pd.DataFrame(
        C, columns="label study disease people circulating local matching local_assay focus".split()
    )
    df["matching"] = df.matching.map(
        {
            "Day": "Same person and day",
            "Visit": "Same person and visit",
            "Donor": "Same donor, timing unverified",
        }
    )
    df["unit"] = "People with paired samples within this study"
    df["focus"] = df.focus.replace(
        {
            "Histology, 49 with 2 sites": "Histology in 186 participants, including a 49-participant subset with two gut sites matched by day"
        }
    )
    df["circulating_assay"] = np.where(df.study.eq("IBDome"), "Olink", df.local_assay)
    save(df, "pairedDesign")
    assert prof.time.nunique() > 1
    follow = prof[(prof.time != "index")][["study", "time", "n"]].copy()
    follow["accession"] = follow.study.map(dict((x[0], x[1]) for x in C))
    follow = follow.rename(columns={"n": "matched_donors"})
    assert follow.accession.notna().all() and len(follow) == 8
    save(follow, "followup")
    inv = pd.DataFrame(
        {
            "disease": ["Crohn disease", "Ulcerative colitis"],
            "participants": [118, 68],
            "dual_site_subset": [28, 21],
        }
    )
    save(inv, "gutSites")
    return C


def layout(rows):
    p = Page("F1", 247)
    a = p.panel("E", (0, 207, 183, 40), "Paired studies", (0, 0, 0, 0))
    a.set_xlim(0, 183)
    a.set_ylim(40, 0)
    a.set_axis_off()

    def txt(x, y, s, bold=False, ha="left"):
        a.text(
            x, y, s, size=9, weight="bold" if bold else "normal", ha=ha, va="center", color="black"
        )

    for x, label, align in [
        (35, "n", "center"),
        (60, "Circulation", "right"),
        (73, "Local site", "left"),
        (100, "Match", "left"),
        (119, "Local assay", "left"),
        (144, "Analysis or follow-up", "left"),
    ]:
        txt(x, 3.45, label, True, align)
    a.plot([1, 182], [6.35, 6.35], lw=0.8, color="#263C60")
    for j, r in enumerate(rows):
        y = 8.8 + j * 4.05
        name, source, dx, n, blood, local, mode, assay, focus = r
        # Narrow linking glyph joins the two materials, independent of count.
        color = {"Day": RED, "Donor": PURPLE, "Visit": TEAL}[mode]
        a.plot([62.5, 70.5], [y, y], color="#7590A2", lw=1.1, zorder=1)
        a.scatter([62.5, 70.5], [y, y], s=16, c=[BLUE, RED], edgecolors="white", lw=0.3, zorder=2)
        a.plot([96.8, 96.8], [y - 1.2, y + 1.2], lw=2.3, color=color, solid_capstyle="butt")
        txt(6.7, y, "COPD flare" if name == "Acute COPD" else name)
        txt(35, y, str(n), True, "center")
        txt(60, y, blood, False, "right")
        txt(73, y, local)
        txt(100, y, mode)
        txt(119, y, assay)
        txt(144, y, focus)
        if j in (1, 4):
            a.plot([6.7, 182], [y + 2.02, y + 2.02], color="#CEDAE4", lw=0.45)
    p.fig.savefig(
        O / "panels/F1E.pdf", bbox_inches=Bbox.from_bounds(0, 0, 183 / 25.4, 40 / 25.4), dpi=600
    )
    plt.close(p.fig)


def assemble():
    meta = json.loads((F / "F1.json").read_text())
    meta["titles"]["E"] = "Paired studies"
    doc = pdf.open()
    mm = 72 / 25.4
    page = doc.new_page(width=183 * mm, height=247 * mm)
    for letter, (x, y, w, h) in meta["boxes"].items():
        name = "F1" + letter + ".pdf"
        out = O / "panels" / name
        if letter != "E":
            src = F / "panels" / name
            assert not out.is_symlink()
            shutil.copyfile(src, out)
            assert src.read_bytes() == out.read_bytes()
        with pdf.open(out) as panel:
            page.show_pdf_page(pdf.Rect(x * mm, y * mm, (x + w) * mm, (y + h) * mm), panel, 0)
    doc.save(O / "F1.pdf", garbage=4, deflate=True)
    page.get_pixmap(dpi=170).save(O / "F1.png")
    doc.close()
    (O / "F1.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2))
    issues, docs, images = qa_pdf.audit("F1", O.parent)
    for nm, rs in [("issues", issues), ("docs", docs), ("images", images)]:
        pd.DataFrame(rs).to_csv(D / (nm + ".tsv"), sep="\t", index=False)
    print("QA", len(issues), issues[:12])


if __name__ == "__main__":
    layout(verify())
    assemble()
