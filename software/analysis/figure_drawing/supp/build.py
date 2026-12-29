from audit_spec import *
import os, sys, math
from scipy.stats import t as student
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import PatternFill, Font, Alignment
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.dimensions import ColumnDimension
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.worksheet.page import PageMargins
import shutil

Path("aggregate").mkdir(exist_ok=True)
Path("source").mkdir(exist_ok=True)
shutil.copyfile(base / "program_catalog" / "program/density.npz", "aggregate/S2_density.npz")
tr = read("Ttransfers").drop_duplicates("dx")
engl = "Rheumatoid arthritis|Behçet disease|Multiple sclerosis|Sepsis|Crohn disease|Ulcerative colitis|Systemic lupus erythematosus|Sjögren disease|Oral lichen planus|Celiac disease|Chronic obstructive pulmonary disease|Axial spondyloarthritis|Asthma|Systemic sclerosis|Endometriosis|Metabolic dysfunction-associated steatohepatitis|Atherosclerosis|Psoriasis|Atopic dermatitis|Lupus nephritis|Periodontitis|Peri-implantitis|Recurrent aphthous stomatitis|Hidradenitis suppurativa|Rhinitis|Pulpitis|Dermatomyositis|IgA nephropathy|Acute pancreatitis|Still disease|Polymyositis|Primary biliary cholangitis|Autoimmune hepatitis|Vitiligo|Interstitial cystitis or bladder pain syndrome|ANCA-associated vasculitis|Guillain–Barré syndrome".split(
    "|"
)
assert len(engl) == len(tr)
translations = dict(zip(tr.name, engl))
dxnames = dict(zip(tr.dx, engl))
atlas = read("Matlas")
program = dict(zip(atlas.signature, atlas.program_name))


archive_folders = "|".join(re.escape(p.name) for p in base.iterdir() if p.is_dir())
archive_path = re.compile(
    r"/(?:home|storage|tmp)/|HiMOHub_[a-z]+[0-9]+|(?:^|[/\s])(?:" + archive_folders + r")/"
)


def prep(f, k):
    a = read(k, keep_default_na=False, na_values=["", "NaN", "nan", "NA"])
    if k == "Pannotation_tests":
        a = a[a.panel.str.startswith("S2" if f == "S2" else "F2")].copy()
        a["panel"] = a.panel.str[-1]
    if k == "Psingles":
        a = a[((a.cluster == "T") & (a.program == "ETV7")) | (a.cluster == "MonoMac.06")].copy()
    if k == "Aatlas":
        a = a[
            (a.modality == "cell")
            & (a.tissue.isin("Skin Gingiva Nose Lung Colon Ileum Synovium Blood".split()))
        ].copy()
        a["display_lineage"] = a.lineage.where(
            a.lineage.isin("Epithelial MonoMac T B Plasma Fibroblast Endothelial".split()), "Other"
        )
    if k == "Acontrasts":
        a = a.query('split=="Held out" and model=="Equal"').copy()
    if k == "Astudies":
        a = a.query(
            'pair=="Epithelial vs MonoMac" and model=="Equal" and in_nmf==False and prior==False'
        ).copy()
    if k in ("Amembers", "Aweights"):
        a = a.query('model=="Study"').copy()
    if k == "Kcoupling" and f == "X3":
        a = a.query('study in ["GSE171012","GSE304063"] and subset=="All" and panel=="Full"').copy()
        for col in ("epi", "mye"):
            rho = a["rho_" + col]
            deg = a.people - 2
            a["nominal_p_" + col] = student.sf(np.abs(rho) * np.sqrt(deg / (1 - rho**2)), deg) * 2
    if k in ["Kroster", "Kgenes"] and f == "X3":
        a = a[a.study.isin(["GSE171012", "GSE304063"])].copy()
    if k.startswith("E") and k != "Eranks" and "version" in a:
        a = a[a.version == "Full"].drop(columns="version")
    if k in ["Eauc", "Egain", "Eroc"]:
        a = a[
            a.family.isin(
                {
                    "X4": ["Primary", "By diagnosis"],
                    "X5": ["Matched Blood", "Matched CRP", "Matched Calprotectin"],
                    "X9": ["Matched Blood", "By diagnosis"],
                }[f]
            )
        ].copy()
    if k.startswith("T"):
        a["name"] = a.name.map(translations)
        assert a.name.notna().all()
        a.insert(1, "program_name", a.family.map(program))
    if k in ("Precurrent", "Ppc_disease"):
        a.insert(1, "program_name", a.program.map(program))
    if k in ("Precurrent", "Psingles"):
        a.insert(4, "diagnosis", a.dx.map(dxnames))
    if k in ("Psingles", "Pgene_pc"):
        a = a.rename(columns={"program": "gene"})
    if k in ("Precurrent", "Psingles", "Pgoblet_genes", "Pgoblet"):
        a = a.rename(columns={"p": "study_tissue"})
    if k == "Pgroups":
        a["score"] = a.score.replace({"PF004": "IFN response"})
    if k == "Pdensity":
        a.insert(0, "grid_index_0based", range(len(a)))
    if k == "Utasks":
        a = a.rename(columns={"id": "task"})
    if k == "Matlas":
        a.insert(0, "panel", np.where(np.arange(len(a)) < 43, "A", "B"))
    a = a.drop(
        columns=["sha256", "file", "donor_field", "common_gsm_with_previous_15"], errors="ignore"
    )
    assert len(a) > 0, (k, "empty")
    for col in a:
        if a[col].dtype == "object":
            u = a[col].dropna().astype(str)
            for j in u.unique():
                assert not archive_path.search(j), (k, col, j)
                if re.search("[\u4e00-\u9fff]", j):
                    print("TRANSLATE", k, col, j)
    return a


def sheet(book, title, df):
    ws = book.create_sheet(title)
    ws.freeze_panes = "B2"
    ws.sheet_view.showGridLines = False
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.print_title_rows = "1:1"
    ws.sheet_properties.tabColor = "177777" if title in ["Guide", "Panels"] else "20456D"
    ws.auto_filter.ref = "A1:" + get_column_letter(len(df.columns)) + str(len(df) + 1)
    ws.row_dimensions[1].height = 24
    for i, c in enumerate(df.columns, 1):
        width = min(
            50,
            max(
                13,
                len(c) + 4,
                4 + max([0] + [len(x) for x in df[c].head(80).fillna("").astype(str)]),
            ),
        )
        if title == "Guide":
            width = 28 if i == 1 else 100
        if title == "Panels":
            width = [10, 10, 34, 40, 31, 36, 49, 38][i - 1]
        ws.column_dimensions[get_column_letter(i)].width = width
    head = []
    for c in df.columns:
        cell = WriteOnlyCell(ws, value=c)
        cell.font = Font(name="Arial", bold=True, color="FFFFFF", size=11)
        cell.fill = PatternFill("solid", fgColor="183751")
        cell.alignment = Alignment(vertical="center")
        head.append(cell)
    ws.append(head)
    for r, row in enumerate(df.itertuples(index=False, name=None), 2):
        vals = []
        for val in row:
            if isinstance(val, str):
                val = ILLEGAL_CHARACTERS_RE.sub("", val)
                if val.startswith("="):
                    val = "'" + val
            elif isinstance(val, float) and not math.isfinite(val):
                val = None
            if title in ["Guide", "Panels"]:
                cell = WriteOnlyCell(ws, value=val)
                cell.font = Font(name="Arial", size=11, color="102840")
                cell.alignment = Alignment(wrap_text=True, vertical="center")
                if r % 2 == 0:
                    cell.fill = PatternFill("solid", fgColor="EAF3F8")
                vals.append(cell)
            else:
                vals.append(val)
        if title in ["Guide", "Panels"]:
            ws.row_dimensions[r].height = 53
        ws.append(vals)


audit.to_csv("audit.tsv", sep="\t", index=False)
for f, ks in keys.items():
    if len(sys.argv) > 1 and f not in sys.argv[1:]:
        continue
    a = {k: prep(f, k) for k in ks.split()}
    w = Workbook(write_only=True)
    w.properties.creator = "HiMOHub"
    w.properties.title = old[f]["title"]
    panels = audit[audit.figure == f].copy()
    panels["source"] = panels.source.str.split(" / ").str[-1]
    content = [
        ("Figure", old[f]["title"]),
        (
            "Reading the sheets",
            "Panels lists the scientific question, sampling unit, test and supporting sheets. A screen may include additional hypotheses that contributed to multiple-testing correction.",
        ),
        (
            "Reporting level",
            "These tables contain aggregate data. Patient identifiers, individual expression profiles and spatial coordinates are omitted. Illustrative fields and patient scatterplots are documented by the corresponding study summaries."
            if f != "S95"
            else "Task labels refer to a fixed set of benchmark questions. No patient records or free-text responses are included.",
        ),
        (
            "Uncertainty",
            "P or pval denotes a nominal P value. Lower and upper confidence limits are labeled lo and hi or low and high. q denotes a false discovery rate adjusted P value. Blank cells indicate missing or inapplicable fields.",
        ),
        (
            "Rows",
            "Counts and estimates can recur across related analyses. Add observations only when sampling units are disjoint.",
        ),
    ]
    notes = {
        "S2": "Density grids are available separately under key x, ordered as in Pdensity. Coordinates, profiles and source-level enrichments refer to high-confidence named cell classes only.",
        "S18": "Pgene_pc gives all gene by cell identity tests. Psingles includes ETV7 in T cells and all genes tested in nonclassical monocytes. Study codes identify comparisons, not individuals. CD 1 and CD 2 share a source.",
        "S76": "Aatlas lists each measured lineage separately. Sum share by display_lineage within each program and tissue to obtain the stacked proportions. Joint refers to synovium.",
        "X3": "The nominal P columns in Kcoupling use the Spearman t approximation from the tabulated rank correlations. Bootstrap P values refer to differences between correlations.",
        "X7": "Acontrasts contains the full equal-weight test family after exclusions. Amembers reports count-based comparisons separately. KRNA and Kcoupling denote intervention studies.",
        "X4": "Eweights gives coefficients before the factor of 100 used in the figure. Estimates use the full gene sets measured in both studies. Eranks also provides the exclusion of all S100 genes.",
        "X6": "The cellular column gives the minimum q among tested lineage assignments for each program. Program counts and gene lists differ for the original and disjoint sets.",
        "S94": "The 19-gene interferon and 11-gene S100 panels are disjoint from S100A8 and S100A9.",
    }
    if f in notes:
        content.append(("Figure-specific notes", notes[f]))
    for k, x in a.items():
        L = ", ".join(panels[panels.source.str.split(", ").map(lambda s: k in s)].panel)
        content.append((k, f"{len(x):,} rows. " + ("Panels " + L if L else "Supporting data")))
    sheet(w, "Guide", pd.DataFrame(content, columns=["Source data", "Description"]))
    sheet(w, "Panels", panels)
    for k, x in a.items():
        sheet(w, k, x)
    w.save("source/" + f + ".xlsx")
    print("OK", f, sum(map(len, a.values())), flush=True)
