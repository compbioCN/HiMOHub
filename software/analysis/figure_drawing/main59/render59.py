"""Build independent panel workbooks, validate statistics and emit the audit manifest.
Run after sourcing backend/env.sh. Upstream tables are read-only.
"""

from paths59 import *
import tempfile, sys, os, math

tempfile.tempdir = str(H)
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.cell import WriteOnlyCell
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table
import pandas as pd

OUT = H / "source"
OUT.mkdir(exist_ok=True)


def same(x, y, rtol=3e-7, atol=1e-12):
    np.testing.assert_allclose(
        np.asarray(x, dtype=float), np.asarray(y, dtype=float), rtol=rtol, atol=atol
    )


def bh(t, group=None, p="p", q="q"):
    for _, f in t.groupby(group) if group else [(None, t)]:
        assert len(f) and f[p].between(0, 1).all()
        same(stats.false_discovery_control(f[p]), f[q], atol=0)


def masks(t, x):
    return np.where(x, "Yes", "No")


def qrows(t, cols, q="q", p="p"):
    return " | ".join(
        " ".join(map(str, row[: len(cols)])) + f" P={row[-2]:.10g}, q={row[-1]:.10g}"
        for row in t[cols + [p, q]].itertuples(index=False, name=None)
    )


def tag(t, shown):
    y = t.copy()
    y.insert(0, "figure_panel", shown)
    return y


def rel(path):
    return str(path.relative_to(R))


def split_genes(g):
    return g.assign(gene=g.genes.str.split("|", regex=False)).explode("gene").drop(columns="genes")


def skinmap(i):
    r, xy, x, v, valid = max(
        [z for z in pick(S, "map") if z[0][0] == i and z[0][3] == "lesion"], key=lambda z: len(z[1])
    )
    assert valid[[5, 1, 0]].all()
    m = pd.DataFrame({"grid_x": xy[:, 0], "grid_y": xy[:, 1]})
    for key, idx in [("IFN", 5), ("S100_complement", 1), ("early_stress", 0)]:
        m[key] = (v[:, idx] + v[:, idx + 6]) / 2
        m[key + "_first"] = v[:, idx]
        m[key + "_second"] = v[:, idx + 6]
    return m


def write_sheet(w, name, t):
    sh = w.create_sheet(name)
    sh.freeze_panes = "B2"
    sh.sheet_view.showGridLines = True
    sh.sheet_properties.pageSetUpPr.fitToPage = True
    sh.sheet_properties.tabColor = "17657A" if name in ("Contents", "Statistics") else "376396"
    sh.row_dimensions[1].height = 24
    fmt = {}
    for j, k in enumerate(t.columns, 1):
        letter = get_column_letter(j)
        if name == "Contents":
            width = [25, 17, 72, 66][j - 1]
        elif name == "Statistics":
            width = [10, 10, 36, 47, 36, 82, 51, 60][j - 1]
        elif t[k].dtype.kind in "if":
            width = max(len(k) + 3, 17)
        else:
            width = min(70, max(len(k) + 4, 16, t[k].iloc[:1000].astype(str).str.len().max() + 3))
        if t[k].dtype.kind == "f":
            fmt[j] = (
                "0.000000000E+00"
                if k in ("p", "q", "q_delta", "p_delta", "first_p", "second_p", "P", "BH_q")
                else "0.00000000"
            )
        sh.column_dimensions[letter].width = width
    sh.auto_filter.ref = f"A1:{get_column_letter(len(t.columns))}{len(t) + 1}"
    h = []
    for k in t.columns:
        v = WriteOnlyCell(sh, str(k))
        v.fill = PatternFill("solid", fgColor="153451")
        v.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        v.alignment = Alignment(vertical="center")
        h.append(v)
    sh.append(h)
    align = Alignment(wrap_text=True, vertical="top")
    normal = Font(name="Arial", size=10, color="000000")
    for i, r in enumerate(t.itertuples(index=False, name=None), 2):
        row = []
        wrap = name in ("Statistics", "Contents") or name.startswith("B_Workflow")
        if len(t) > 20000:
            sh.append(list(r))
            continue
        lines = 1
        for j, x in enumerate(r, 1):
            if pd.isna(x) or x == "":
                row.append(None)
                continue
            c0 = WriteOnlyCell(sh, x)
            if isinstance(x, str):
                c0.data_type = "s"
                if wrap:
                    lines = max(
                        lines,
                        math.ceil(
                            len(x) / max(1, sh.column_dimensions[get_column_letter(j)].width - 5)
                        ),
                    )
            if j in fmt:
                c0.number_format = fmt[j]
            c0.font = normal
            if wrap:
                c0.alignment = align
            row.append(c0)
        if wrap:
            sh.row_dimensions[i].height = min(405, 16 * (lines + 1))
        sh.append(row)


class Book:
    def __init__(self, num):
        self.num = num
        self.frames = {}
        self.audit = []
        self.info = []

    def add(self, k, t, desc, src=None):
        assert len(t) > 0 and len(k) <= 31 and not k in self.frames and t.columns.is_unique
        no = {
            "pid",
            "subject",
            "patient",
            "visit_key",
            "donor",
            "patient_id",
            "uid",
            "who",
            "sample_id",
            "barcode",
            "section",
            "sample",
        }
        assert not no.intersection(t.columns), no.intersection(t.columns)
        assert np.isfinite(t.select_dtypes(include="number").fillna(0).to_numpy()).all()
        if src is None:
            src = t.attrs.get("origin")
        if isinstance(src, Path):
            src = rel(src)
        assert src, k
        self.info.append([k, len(t), desc, src])
        self.frames[k] = t

    def auditrow(self, k, scope, test, n, p, source, note):
        assert all(f in self.frames for f in source.split(", "))
        self.audit.append(
            [
                f"F{self.num}",
                k,
                scope,
                test,
                n,
                p,
                "Fig" + str(self.num) + ".xlsx / " + source,
                note,
            ]
        )

    def save(self):
        assert (
            "".join(r[1] for r in self.audit)
            == {5: "ABCDEF", 6: "ABCDEFGHIJKL", 7: "ABCDEFGH", 8: "ABCDEFGHIJ", 9: "ABCDEFG"}[
                self.num
            ]
        )
        a0 = pd.DataFrame(
            self.audit,
            columns=["figure", "panel", "scope", "test", "n", "p_or_q", "source", "note"],
        )
        a0.to_csv(H / f"audit{self.num}.tsv", sep="\t", index=False)
        w = Workbook(write_only=True)
        w.properties.creator = "HiMOHub"
        w.properties.title = f"Figure {self.num} | Source data"
        write_sheet(
            w,
            "Contents",
            pd.DataFrame(
                [
                    [
                        "Statistics",
                        len(self.audit),
                        "Panel guide. Intervals are 95% confidence intervals. P values are two-sided unless the row is descriptive. q denotes Benjamini–Hochberg correction. Empty cells denote unavailable or inapplicable values.",
                        "HiMOHub working release 29",
                    ]
                ]
                + self.info,
                columns=[
                    "Worksheet",
                    "Records",
                    "Data and interpretation",
                    "Source in the analysis archive",
                ],
            ),
        )
        write_sheet(w, "Statistics", a0)
        for k, t in self.frames.items():
            write_sheet(w, k, t)
        name = OUT / f"Fig{self.num}.xlsx"
        temp = name.with_name(name.stem + ".tmp.xlsx")
        w.save(temp)
        chk = load_workbook(temp, read_only=True)
        assert chk.sheetnames == ["Contents", "Statistics"] + list(self.frames)
        for k, t in self.frames.items():
            sh = chk[k]
            rows = iter(sh.values)
            assert list(next(rows)) == list(t.columns)
            assert sum(1 for _ in rows) == len(t)
        chk.close()
        temp.replace(name)
        print(
            name,
            len(self.frames) + 2,
            "sheets",
            sum(len(x) for x in self.frames.values()),
            "records",
            flush=True,
        )


def fig9():
    book = Book(9)
    add = book.add
    u = book.auditrow
    cat = R / "cellular_landscape/landscape/catalog.tsv"
    prog = pd.read_table(cat)
    proj = R / "cellular_landscape/perstudy/audit.tsv"
    sites = pd.read_table(proj)
    assert len(prog) == 85 and len(sites) == 260 and sites.profiles.sum() == 23031807
    add(
        "A_Release",
        pd.DataFrame(
            [
                ["Named cell and nuclear profiles", sites.profiles.sum()],
                ["Cell and nuclear projects", len(sites)],
                ["Consensus programs", len(prog)],
                ["Assay result tables at release 29", 3063],
                ["Distinct projects in the assay tables", 2234],
            ],
            columns=["Measure", "Count"],
        ),
        "Snapshot in the figure. Distinct assay project identifiers may overlap with the cell atlas.",
        "clinical_and_agent_studies/release/Methods_29.md and Legends_29.md, Fig. 9A",
    )
    add(
        "A_Projects",
        sites[["project", "profiles", "lineages", "subtypes", "genes"]],
        "Named profiles per project in the reference atlas analysis population.",
        proj,
    )
    add(
        "A_Programs",
        prog[["name", "genes", "representatives"]],
        "Gene memberships and six representative genes for each program. Names preserve the original atlas dictionary.",
        cat,
    )
    gl = R / "reference_atlas/report/global.tsv.gz"
    q = pd.read_table(gl)
    assert q.n.sum() == 23031807
    f = (
        q.groupby(["x", "y", "lineage"], as_index=False, sort=False)
        .n.sum()
        .sort_values("n")
        .drop_duplicates(["x", "y"], keep="last")
    )
    t = q.groupby(["x", "y"]).n.sum().rename("bin_total")
    f = f.rename(columns={"n": "lineage_count"}).join(t, on=["x", "y"]).sort_values(["x", "y"])
    assert f.bin_total.sum() == 23031807
    add(
        "A_Atlas_bins",
        f,
        "Occupied bins colored by the most abundant cell class, using the original plotting order to break ties. x and y are grid coordinates.",
        gl,
    )
    path = R / "reference_atlas/report/Atlas_global_lineages.tsv"
    add(
        "A_Classes",
        pd.read_table(path)[["lineage", "label", "profiles", "color"]],
        "Atlas class key and colors.",
        path,
    )
    add(
        "A_Skin",
        skinmap("Skin I")[["grid_x", "grid_y", "IFN"]],
        "GSE206391. Same lesional section as Fig. 6A. Origin and scale follow Fig. 6A.",
        S / "private/map.pkl",
    )
    add(
        "B_Workflow",
        pd.DataFrame(
            [
                ["Supervisor", "Routes the question to one or more roles."],
                ["Atlas", "Looks up project summaries and gene sets."],
                ["Research", "Retrieves study references from the fixed catalogue."],
                ["Analysis", "Selects clinical comparisons or requests recalculation."],
                ["Executor", "Checks operations and returns numerical results from pinned tables."],
            ],
            columns=["Component", "Function"],
        ),
        "The first four entries share the same model. The executor is deterministic.",
        W / "agents29/engine29.py",
    )
    t = a("C_expression").dropna(axis=1, how="all")
    all0 = a("C_all_lineages").dropna(axis=1, how="all")
    same(t.relative_mean, t["mean"] / t.groupby("gene")["mean"].transform("max"))
    assert all(t.loc[t.groupby("gene")["mean"].idxmax(), "lineage"] == "MonoMac")
    add(
        "C_Heatmap",
        t,
        "Mean log(1 + counts per 10,000) over measured profiles. Relative means divide by the largest plotted mean per gene. Percent is the percentage detected.",
    )
    add(
        "C_All_classes",
        all0,
        "All nine measured lineages including three with fewer than 100 profiles.",
    )
    d = a("D_mean")
    add(
        "D_Estimates",
        d,
        "Equally weighted mean of source correlations with 95% t confidence limits. BH correction across 53 programs for each exclusion rule.",
    )
    add(
        "D_Source_points",
        a("D_sources"),
        "r is the average adjusted cross-lineage correlation. n counts source-specific donor codes.",
    )
    lookup = V / "modules28/public/Module28_screen.tsv"
    valid = pd.read_table(lookup).query("partition=='Validation'").program
    assert len(valid) == 53
    path = V / "modules28/public/Module28_study.tsv"
    data = pd.read_table(path).query("fold=='Held out' and program in @valid")
    allstats = []
    for omit in ["None", "GSE163314"]:
        vv = data[data.source.ne(omit)]
        q = []
        for label, x in vv.groupby("program"):
            test = stats.ttest_1samp(x.mean_r, 0)
            ci = test.confidence_interval()
            q.append(
                dict(
                    omit=omit,
                    program=label,
                    sources=len(x),
                    donor_records=x.n.sum(),
                    mean=x.mean_r.mean(),
                    lo=ci.low,
                    hi=ci.high,
                    p=test.pvalue if len(x) >= 4 else 1.0,
                    estimable=len(x) >= 4,
                )
            )
        r = pd.DataFrame(q)
        assert len(r) == 53
        r["q"] = stats.false_discovery_control(r.p)
        allstats.append(r)
    st = pd.concat(allstats)
    same(
        st.query("program=='S100 response'")[["mean", "lo", "hi", "p", "q"]],
        d[["mean", "low", "high", "p", "q"]],
    )
    add(
        "D_Test_family",
        st,
        "All 53 tests in each BH family, recalculated from source-level means. A program retained with fewer than four sources contributes P = 1 to the correction.",
        rel(path) + " and " + rel(lookup),
    )
    add(
        "D_All_source_means",
        data[["source", "project", "partner", "tissue", "n", "program", "mean_r"]],
        "Full program definitions from the cross-lineage screen. Remove the indicated project before averaging sources.",
        path,
    )
    add(
        "E_AUROC",
        a("E_AUROC"),
        "Participants in remission with blood and tissue measurements. Marker is peak gut S100A8/A9. Blood is the matched blood score.",
    )
    add(
        "E_Comparison",
        a("E_paired"),
        "Paired gut minus blood AUROC, 95% DeLong interval, two-sided P and adjusted q.",
    )
    file = V / "clinical28/public/Clinical28_gain.tsv"
    g = pd.read_table(file).query("version=='Full' and group=='Blood'")
    assert len(g) == 6
    bh(g)
    add(
        "E_Test_family",
        g,
        "All six prespecified paired differences in the blood and fluid comparator family. The figure shows Matched Blood in remission.",
        file,
    )
    pairs = a("G_pairs")
    scores = a("F_benchmark")
    add(
        "F_Correct",
        scores,
        "Wilson intervals for complete answers. A task contributes one result for each method.",
    )
    add(
        "G_Contrasts",
        pairs,
        "Accuracy differences as fractions. Multiply by 100 for percentage points. Wins and losses refer to the first method.",
    )
    file = W / "review/public/Agent29_tasks.tsv"
    tasks = pd.read_table(file)
    pt = tasks.pivot(index="id", columns="mode", values="correct")
    assert len(pt) == 120 and len(tasks) == 360
    for v in scores.itertuples():
        assert pt[v.mode].sum() == v.correct
        ii = stats.binomtest(int(v.correct), 120).proportion_ci(method="wilson")
        same([v.lo, v.hi], [ii.low, ii.high])
    for v in pairs.itertuples():
        diff = (pt[v.first] - pt[v.second]).to_numpy()
        same([v.wins, v.losses], [(diff > 0).sum(), (diff < 0).sum()])
        same(v.p, stats.binomtest(v.wins, v.wins + v.losses).pvalue)
        ci = np.percentile(
            np.random.default_rng(2901).choice(diff, (20000, len(diff))).mean(axis=1), [2.5, 97.5]
        )
        same([v.lo, v.hi], ci)
    bh(pairs)
    add(
        "FG_Tasks",
        tasks[
            ["id", "group", "language", "reference_steps", "mode", "correct", "valid", "returned"]
        ].rename(columns={"id": "task"}),
        "Internal task labels link the three methods. No clinical identifiers. correct = 1 requires all requested results or an appropriate refusal.",
        file,
    )
    u(
        "A",
        "Frozen research catalogue",
        "Descriptive",
        "23,031,807 profiles, 260 projects, 85 programs, 1,384 mapped spots",
        "Not tested",
        "A_Release, A_Projects, A_Programs, A_Atlas_bins, A_Classes, A_Skin",
        "The source atlas is restricted to high-confidence named profiles.",
    )
    u(
        "B",
        "Tool routing",
        "Architecture diagram",
        "Four roles sharing one model",
        "Not tested",
        "B_Workflow",
        "Single-pass routing to a deterministic executor.",
    )
    u(
        "C",
        "GSE163314 blood",
        "Descriptive expression means",
        "6 genes by 6 lineages with ≥100 profiles, 54,026 measured profiles",
        "Not tested",
        "C_Heatmap, C_All_classes",
        "Gene-wise rescaling within the displayed lineages.",
    )
    u(
        "D",
        "S100 response with and without GSE163314",
        "Two-sided one-sample t tests across sources, BH over 53 programs separately per analysis",
        "13 sources (136 donor records) and 12 sources (128 records)",
        qrows(d.fillna({"omit": "None"}), ["omit"]),
        "D_Estimates, D_Source_points, D_Test_family, D_All_source_means",
        "Diamonds and 95% t intervals. The two estimates are nested.",
    )
    u(
        "E",
        "MSCCR activity at any graded intestinal site",
        "Two-sided paired DeLong normal test, BH over 6 comparisons",
        "131 people in endoscopic remission, 34 active",
        qrows(a("E_paired"), ["scope"]),
        "E_AUROC, E_Comparison, E_Test_family",
        "S100A8/A9 is a two-gene marker. Concurrent activity uses Nancy ≥2.",
    )
    u(
        "F",
        "Internal task accuracy",
        "Binomial proportions, 95% Wilson intervals",
        "120 tasks per method, 60 English and 60 Chinese",
        "Contrasts in G",
        "F_Correct, FG_Tasks",
        "Single 103, team 82 and rules 74 complete answers.",
    )
    u(
        "G",
        "Differences in complete-answer rates",
        "Two-sided exact McNemar tests, BH across three pairs",
        "120 matched tasks per pair",
        qrows(pairs, ["first", "second"]),
        "G_Contrasts, FG_Tasks",
        "95% percentile intervals from 20,000 paired bootstrap draws.",
    )
    book.save()


def verify_t(x, row, estimate="estimate"):
    test = stats.ttest_1samp(x, 0)
    ci = test.confidence_interval()
    same(
        [np.mean(x), ci.low, ci.high, test.pvalue],
        [getattr(row, estimate), row.lo, row.hi, row.p],
        rtol=3e-6,
    )


def fig5():
    book = Book(5)
    add = book.add
    u = book.auditrow
    h = b("histogenes")
    v = b("genesummary")
    t = b("triplet")
    g = b("genes")
    src = b("gene_sources")
    ss = b("shares")
    cc = b("coordination")
    epi = b("epithelial")
    rv = b("reversal")
    for df in [h, v, rv]:
        bh(df)
    bh(rv, p="p_delta", q="q_delta")
    bh(t, group="fold")

    def panel(x):
        return np.where(x.program.eq("IFN"), "A", "B")

    g["display_order"] = g.gene.map(
        v[v.fold == "Discovery"]
        .set_index("gene")
        .groupby("program")
        .estimate.rank(ascending=False, method="first")
    ).astype(int)
    g["trimmed_out"] = g.gene.isin(["S100A8", "S100A9", "S100A12"])
    add(
        "AB_Genes",
        tag(
            g.sort_values(["program", "display_order"]),
            panel(g.sort_values(["program", "display_order"])),
        ),
        "A and B use 29 IFN and 28 S100 genes. Rank refers to the filtered list. Arm defines the rotating three-way gene split in E.",
    )
    for x in v.itertuples():
        z = src[(src.fold == x.fold) & (src.gene == x.gene)]
        assert len(z) == x.sources and z.people.sum() == x.people
        verify_t(z.contrast, x)
        same(z[["T", "MonoMac", "other"]].mean().to_numpy(), [x.T, x.MonoMac, x.other])
    add(
        "AB_Expression",
        tag(v, panel(v)),
        "Equally weighted source means of donor log2(1 + CPM). T, MonoMac and other map to T, M and P. The estimate is M minus T. Its t test and BH correction across 114 contrasts are separate from the injury tests.",
    )
    add(
        "AB_Source_means",
        tag(src, panel(src)),
        "Each source used one matched partner lineage. people counts donor codes with a measured transcript in all three lineages.",
    )
    add(
        "AB_Injury",
        tag(h, panel(h)),
        "Gene SD per unit of normalized histological injury after site adjustment and within-visit centering. Two-sided participant-clustered t tests, BH across 114 tests. Dot indicates q < 0.05.",
    )
    add(
        "CD_Weights",
        tag(ss, np.where(ss.analysis == "Full", "C, D", "D")),
        "Each donor score is divided by the sum of the three lineage scores before averaging within source. Depth 5000 averages 50 subsamples. Omit S100 genes removes S100A8, S100A9 and S100A12. The block field is a study identifier.",
    )
    showt = t.contrast.isin(["IFN", "S100", "mixed", "IFN_minus_S100"])
    panel_t = np.where(
        t.contrast.eq("MonoMac_difference"), "D", np.where(showt, "E", "Family only")
    )
    add(
        "DE_Test_family",
        tag(t, panel_t),
        "BH correction covers ten tests per partition. Full and trimmed contrasts use S100 minus IFN. Breadth uses IFN minus S100. Intervals are two-sided 95% t intervals across equally weighted sources.",
    )
    add(
        "E_Correlations",
        tag(cc, np.where(cc.mixed.notna(), "E", "Ineligible")),
        "Adjusted rank correlations of non-overlapping gene sets and means across the three lineage pairs. Empty estimates identify ineligible sources.",
    )
    for row in t.itertuples():
        z = (
            cc[cc.fold.eq(row.fold)]
            if row.analysis == "Coordination"
            else ss[ss.fold.eq(row.fold) & ss.analysis.eq(row.analysis)]
        )
        z = z[row.contrast].dropna()
        assert len(z) == row.sources
        verify_t(z, row)
    fg = ["LAMP3", "KCNJ15", "STEAP4", "LGALS2"]
    add(
        "F_Source_points",
        tag(epi, np.where(epi.gene.isin(fg), "F", "Family only")),
        "diff is the matched source mean of epithelial minus monocyte/macrophage expression. n counts eligible donor codes. The three share columns report recovered counts and do not enter F.",
    )
    flag = rv.gene.isin(fg) & rv["first"].eq("Intestine") & rv.second.eq("Airway or lung")
    for j in rv[flag].itertuples():
        x = epi[epi.gene == j.gene]
        test = stats.ttest_ind(
            x.loc[x.group == j.first, "diff"], x.loc[x.group == j.second, "diff"], equal_var=False
        )
        ci = test.confidence_interval()
        same([test.pvalue, ci.low, ci.high], [j.p_delta, j.lo, j.hi])
    add(
        "F_Organ_tests",
        tag(rv, np.where(flag, "F", "Family only")),
        "The plotted comparison is delta (first minus second), with Welch p_delta and q_delta over 171 tests. The p and q columns refer to a separate opposing-sign test and are not plotted.",
    )
    for key, k, n in [
        ("A", "IFN", "29 genes, 28–30 discovery and 13 held-out sources per gene"),
        ("B", "S100", "28 genes, 28–30 discovery and 12–13 held-out sources per gene"),
    ]:
        n1 = h[h.program.eq(k)]
        u(
            key,
            k + " expression and injury slopes",
            "Expression means. Two-sided clustered t tests for injury slopes, BH across 114 gene–study estimates",
            n + "; IBDome 50 and MSCCR 451 participants",
            qrows(n1, ["gene", "study"]),
            "AB_Genes, AB_Expression, AB_Source_means, AB_Injury",
            "Only AB_Injury supplies the dots. Entries in AB_Expression report a separate lineage test.",
        )
    u(
        "C",
        "Mean monocyte/macrophage weight within a source",
        "Descriptive",
        "30 discovery and 13 held-out sources, 1,168 and 136 donor codes",
        "Full comparison in D",
        "CD_Weights",
        "Each point describes one source. Dashed diagonal denotes equal weights.",
    )
    u(
        "D",
        "Paired difference in relative weight",
        "Two-sided one-sample t test on source differences, BH across 10 tests within each partition",
        "30 discovery and 13 held-out sources",
        qrows(t[t.contrast == "MonoMac_difference"], ["analysis", "fold"]),
        "CD_Weights, DE_Test_family",
        "S100 minus IFN. Bars show 95% t intervals.",
    )
    u(
        "E",
        "Mean adjusted rank correlation or difference",
        "Two-sided one-sample t test, BH over the same 10 tests per partition as D",
        "28 discovery and 13 held-out sources, 1,134 and 136 donor codes",
        qrows(t[showt], ["contrast", "fold"]),
        "E_Correlations, DE_Test_family, AB_Genes",
        "Δ is IFN minus S100. Bars show 95% t intervals.",
    )
    u(
        "F",
        "Epithelial minus myeloid expression across organs",
        "Two-sided Welch tests of source means, BH across 171 gene–organ comparisons",
        "8 intestinal and 6 respiratory sources. 4 skin sources shown for context",
        qrows(rv[flag], ["gene"], "q_delta", "p_delta"),
        "F_Source_points, F_Organ_tests",
        "The q labels test the intestinal versus respiratory contrast. An opposing-sign test uses separate q values.",
    )
    book.save()


def fig6():
    book = Book(6)
    add = book.add
    u = book.auditrow
    src = S / "private/map.pkl"
    scope = s("spatial_scope")
    add(
        "Study_scope",
        scope,
        "Counts before response-specific masking. Edges count undirected adjacent spot pairs. Multiple sections may come from a single participant or specimen.",
    )
    maps = s("maps")
    for i, prefix, name in [(0, "ABC", "Skin I"), (1, "DEF", "Skin II")]:
        m = skinmap(name)
        r = maps.loc[maps.dataset.eq(name)].iloc[0]
        assert len(m) == r.spots
        add(
            prefix + "_Spots",
            m,
            f"{r.study}. Each spot is the mean of two standardized residual scores. First and second give the two disjoint sets. Scale limits are ±1.5. Grid y increases downwards.",
            src,
        )
        for key, prog in zip(prefix, ["IFN response", "S100 and complement", "Early stress"]):
            u(
                key,
                prog + " in " + name,
                "Spatial map of adjusted scores",
                f"{r.spots:,} spots in one lesional section from {r.study}",
                "Not tested",
                prefix + "_Spots, Study_scope",
                "The largest eligible lesion section from each study was selected before viewing scores.",
            )
    path = V / "endotypes28/public/Gradient28_tree.tsv"
    t = pd.read_table(path)
    t = t[t.branch.notna() | t.program.eq("IFN response")].copy()
    t["branch"] = t.branch.fillna("IFN response")
    proxy = "LST1 CSF1R TYROBP AIF1 FCER1G KRT8 KRT18 KRT19 EPCAM KRT14 KRT5 DCN COL1A1 COL1A2 PDGFRA VWF PECAM1 CDH5 CLDN5 TRAC CD3D CD3E CD2 CD79A MS4A1 CD19 BANK1".split()
    z = split_genes(t[["branch", "program", "genes"]])
    z = z[~z.gene.isin(proxy)].copy()
    z["half"] = z.groupby("program").cumcount() % 2 + 1
    add(
        "Gene_sets",
        z,
        "Ranked, exclusive gene lists after removal of six lineage marker sets. The alternating split is fixed. A section must meet measurement requirements for each half independently.",
        rel(path) + " and " + rel(S / "space.py"),
    )
    sp = s("spatial")
    les = s("lesions")
    comp = s("spatial_pair")
    for f in [sp, les, comp]:
        bh(f)
    xx = pick(S, "sections")
    scopeA = (
        xx[xx.state.isin(["lesion", "disease"])]
        .groupby(["source", "subject", "axis", "band"])[["within", "between"]]
        .mean()
        .unstack("band")
    )
    scopeA.columns = ["_".join(v) for v in scopeA.columns]
    scopeA["local"] = scopeA.within_Adjacent - scopeA.within_Distant
    scopeA["excess"] = scopeA.within_Adjacent - scopeA.between_Adjacent
    scopeA = (
        scopeA.reset_index()
        .drop(columns="subject")
        .sort_values(["source", "axis", "within_Adjacent"])
    )
    for r in sp.itertuples():
        h = scopeA[(scopeA.source == r.source) & (scopeA.axis == r.axis)][r.test].dropna()
        assert len(h) == r.units
        verify_t(h, r, "mean")
    add(
        "GH_Unit_scores",
        scopeA,
        "One row per affected study unit and response. Section correlations were averaged within each unit. local = adjacent minus distant. excess = within-response minus cross-response correlation.",
        S / "private/sections.pkl",
    )
    g = sp.test.eq("within_Adjacent")
    h = sp.test.eq("local") & sp.source.str.startswith("Skin")
    add(
        "GH_Spatial_tests",
        tag(sp, np.select([g, h], ["G", "H"], default="Family only")),
        "Mean correlations or differences with 95% t limits. The 108 rows form one BH family. Only affected sections enter these tests.",
    )
    u(
        "G",
        "Adjacent-spot correlation for six responses",
        "Two-sided one-sample t tests across independent source units, BH across 108 tests",
        "57 affected person or specimen units in 77 sections. Response-specific n = 5–18 per study",
        qrows(sp[g], ["source", "axis"]),
        "GH_Spatial_tests, GH_Unit_scores, Study_scope",
        "Dots mark q < 0.05. Colors saturate at ±0.08.",
    )
    u(
        "H",
        "Adjacent minus distant correlation",
        "Two-sided one-sample t tests, BH across same 108 tests as G",
        "12 Skin I and 9 Skin II participants",
        qrows(sp[h], ["source", "axis"]),
        "GH_Spatial_tests, GH_Unit_scores",
        "Filled symbols mark q < 0.05. Bars give 95% t intervals.",
    )
    p = (
        xx[(xx.band == "Adjacent") & xx.state.isin(["lesion", "reference"])]
        .groupby(["source", "subject", "axis", "state"])
        .within.mean()
        .unstack()
        .reset_index()
    )
    assert len(p) == 126 and p[["reference", "lesion"]].notna().all().all()
    p["change"] = p.lesion - p.reference
    paired = p.pivot(index=["source", "subject"], columns="axis", values="change").reset_index()
    assert len(paired) == 21
    ax = {"IFN response": "I", "S100 and complement": "J", "Early stress": "K"}
    key = (
        les.axis.map(ax)
        .where(les.source.eq("Skin") & les.term.eq("Adjacent"))
        .fillna("Family only")
    )
    add(
        "IJK_Pairs",
        tag(p.drop(columns="subject"), p.axis.map(ax).fillna("Family only")).sort_values(
            ["axis", "source", "reference"]
        ),
        "Reference and lesional sites from the same person occupy one row, ordered by source and reference r. Pairs are not linked across rows.",
        S / "private/sections.pkl",
    )
    add(
        "IJK_Skin_tests",
        tag(les, key),
        "Skin is the pooled within-person contrast. Local denotes adjacent minus distant. All 54 paired differences form one BH family.",
    )
    for axis, k in ax.items():
        row = les[key.eq(k)]
        verify_t(p[p.axis == axis].change, next(row.itertuples()), "beta")
        u(
            k,
            axis + " in paired skin",
            "Two-sided paired t test, BH over 54 comparisons",
            "21 paired participants across two skin studies",
            qrows(row, ["axis"]),
            "IJK_Pairs, IJK_Skin_tests",
            "Black lines join pooled means. Purple and green lines show within-person comparisons in Skin I and II.",
        )
    cmp = comp[comp.source.eq("Both")].copy()
    for r in cmp.itertuples():
        verify_t(paired[r.axis] - paired[r.comparator], r, "beta")
    v = cmp[
        ((cmp.axis == "Early stress") & (cmp.comparator == "IFN response"))
        | ((cmp.axis == "IFN response") & (cmp.comparator == "S100 and complement"))
    ].copy()
    assert len(v) == 2
    i = v.comparator.eq("IFN response")
    v.loc[i, ["beta", "lo", "hi"]] = -v.loc[i, ["beta", "hi", "lo"]].to_numpy()
    v.loc[i, ["axis", "comparator"]] = ["IFN response", "Early stress"]
    add(
        "L_IFN_contrasts",
        v,
        "Differences in lesion minus reference r, oriented as IFN minus comparator. For early stress the source estimate is negated and the confidence limits reversed.",
        comp.attrs["origin"],
    )
    add(
        "L_Test_family",
        comp,
        "All 45 paired differences, retaining original contrast directions. Both denotes the pooled skin comparison.",
    )
    v0 = pd.DataFrame(
        {
            "source": paired.source,
            "IFN_minus_early": paired["IFN response"] - paired["Early stress"],
            "IFN_minus_S100_comp": paired["IFN response"] - paired["S100 and complement"],
        }
    ).sort_values(["source", "IFN_minus_early"])
    add(
        "L_Paired_changes",
        v0,
        "Per-person changes in spatial r for IFN minus each comparator. Rows are ordered independently of IJK_Pairs.",
        S / "private/sections.pkl",
    )
    u(
        "L",
        "Differences in lesion-associated change",
        "Two-sided paired t tests, BH across 45 contrasts",
        "21 paired participants",
        qrows(v, ["comparator"]),
        "L_IFN_contrasts, L_Paired_changes, L_Test_family",
        "IFN minus each comparator. S100 denotes the S100 and complement branch. Bars give 95% t intervals.",
    )
    book.save()


def fig7():
    book = Book(7)
    add = book.add
    u = book.auditrow
    data = dict(pick(B, "region"))
    inj = b("injury")
    cm = b("composition")
    reg = b("regional")
    ad = b("adjusted")
    pa = b("paired")
    for t in [inj, cm, reg, ad, pa]:
        bh(t)
    for t in [inj, cm, ad]:
        df = t.people - 1
        se = (t.hi - t.lo) / (2 * stats.t.ppf(0.975, df))
        same(stats.t.sf(np.abs(t.estimate / se), df) * 2, t.p, atol=1e-13, rtol=1e-5)
    for j, (study, dt) in enumerate(data.items()):
        k = "AB"[j]
        v = dt[["IFN", "S100", "injury"]]
        v = v - v.groupby(dt.visit_key).transform("mean")
        assert np.abs(v.groupby(dt.visit_key).sum().to_numpy()).max() < 1e-8
        v.columns = ["delta_IFN", "delta_S100", "delta_injury"]
        v["color_value"] = np.sign(v.delta_injury) * np.sqrt(np.abs(v.delta_injury))
        name = k + "_Site_differences"
        add(
            name,
            v.sort_values(["delta_IFN", "delta_S100"]),
            study
            + " site scores minus the within-visit mean. Only centered coordinates are retained. color_value is the signed square root of the injury difference.",
            B / "private/region.pkl",
        )
        u(
            k,
            study + " centered scores",
            "Descriptive site differences",
            f"{len(dt):,} sites, {dt.visit_key.nunique()} visits or sampling blocks, {dt.pid.nunique()} participants",
            "Not tested",
            name,
            "Each site contributes one point. Site and participant identifiers are omitted.",
        )
    core = inj.test.eq("Joint injury on scores") & inj["mask"].eq("Full")
    marker = cm.program.isin(["IFN", "S100"])
    add(
        "CD_Regional_models",
        tag(inj, np.where(core, inj.study.map({"IBDome": "C", "MSCCR": "D"}), "Family only")),
        "Joint injury on scores gives injury change per SD of each program. Other rows use standardized score as outcome. BH over 40 coefficients. Both means CD and UC combined.",
    )
    add(
        "CD_Lineage_models",
        tag(cm, np.where(marker, cm.study.map({"IBDome": "C", "MSCCR": "D"}), "Family only")),
        "Joint injury model with four marker scores. BH across 24 coefficients including the marker terms. Omit S100 genes refers to S100A8, S100A9 and S100A12.",
    )
    add(
        "CD_Program_genes",
        b("genes"),
        "Disjoint gene panels used for the full scores. Rank and split identifiers retain original program order.",
    )
    add(
        "CDF_Marker_genes",
        pd.DataFrame(
            [
                ["Phagocytes", "TYROBP FCER1G CSF1R AIF1 LST1"],
                ["T cells", "CD3D CD3E CD2"],
                ["Stroma", "DCN LUM COL1A1 COL3A1"],
                ["Epithelium", "KRT8 KRT18 KRT19 EPCAM"],
            ],
            columns=["Lineage", "Genes"],
        ),
        "Lineage expression proxies are covariates. They do not directly measure cell proportions.",
        B / "localization.py",
    )
    for j, (study, dt) in enumerate(data.items()):
        k = "CD"[j]
        ci = inj[core & inj.study.eq(study)]
        cm0 = cm[marker & cm.study.eq(study)]
        count = dt.groupby("dx").pid.nunique()
        u(
            k,
            study + " local injury per program SD",
            "Participant-weighted joint least squares, two-sided participant-clustered t tests. BH over 40 regional and 24 marker-adjusted estimates separately",
            f"{dt.pid.nunique()} participants, {count.CD} CD and {count.UC} UC",
            qrows(ci, ["dx", "program"]) + " | Markers " + qrows(cm0, ["mask", "program"]),
            "CD_Regional_models, CD_Lineage_models, CD_Program_genes, CDF_Marker_genes",
            "Site indicators and visit centering in every model. Bars are 95% t intervals.",
        )
    v = reg["mask"].eq("Full")
    add(
        "E_Concordance",
        tag(reg, np.where(v, "E", "Family only")),
        "Correlation of residual scores across distinct ordered site pairs after diagnosis and anatomical adjustment. BH over 12 estimates including the trimmed scores.",
    )
    u(
        "E",
        "Concordance and IFN minus S100 difference",
        "Two-sided bootstrap tails, 9,999 participant resamples. BH across 12 estimates",
        "50 IBDome and 451 MSCCR participants",
        qrows(reg[v], ["study", "program"]),
        "E_Concordance",
        "95% percentile intervals. Anatomical and diagnostic effects refit per replicate.",
    )
    gf = ad.gene.isin(["LGALS2", "S100A8", "KCNJ15", "LAMP3"])
    add(
        "F_Gene_slopes",
        tag(ad, np.where(gf, "F", "Family only")),
        "Gene expression SD per unit of injury with four marker covariates. BH over 114 tests. I = IBDome, M = MSCCR.",
    )
    u(
        "F",
        "Marker-adjusted gene SD per injury unit",
        "Weighted least squares with two-sided participant-clustered t tests, BH across 114 coefficients",
        "50 IBDome and 451 MSCCR participants",
        qrows(ad[gf], ["gene", "study"]),
        "F_Gene_slopes, CDF_Marker_genes",
        "Bars are 95% t intervals. The KCNJ15 interval in IBDome extends to 2.92132.",
    )
    diff = pa.program.eq("IFN_minus_S100")
    add(
        "GH_Blood_gut",
        tag(pa, np.where(diff, "H", "G")),
        "Spearman correlations and IFN minus S100 differences. Crohn refers to GSE100833. IBDverse compares ileum with blood. Each row is a separate context within one 21-test BH family.",
    )
    add(
        "GH_Assayed_genes",
        b("matchedgenes"),
        "Genes variable in both matched compartments in GSE100833 and IBDverse. MSCCR uses all 29 IFN and 28 S100 genes listed in CD_Program_genes.",
    )
    points = []
    for label, bl, bi in pick(B, "paired"):
        assert bl.index.equals(bi.index)
        rr = pa[pa.context.eq(label)].set_index("program").estimate
        for item in ["IFN", "S100"]:
            x = bl[item].rank().to_numpy()
            y = bi[item].rank().to_numpy()
            same(np.corrcoef(x, y)[0, 1], rr[item])
        same(rr.IFN - rr.S100, rr.IFN_minus_S100, atol=1e-9)
        df = pd.concat(
            [bl.rank().add_prefix("blood_"), bi.rank().add_prefix("gut_")], axis=1
        ).reset_index(drop=True)
        df.insert(0, "context", label)
        points.append(df.sort_values(["blood_IFN", "gut_IFN"]))
    add(
        "GH_Matched_ranks",
        pd.concat(points),
        "Ranks within each context, with tied values assigned their mean rank. A row links blood and gut for a single participant within a context. Rows do not link participants across contexts.",
        B / "private/paired.pkl",
    )
    for p0, ix, what in [
        ("G", ~diff, "Spearman correlations"),
        ("H", diff, "Paired differences of Spearman correlations"),
    ]:
        u(
            p0,
            what,
            "Two-sided bootstrap tails, 9,999 paired participant draws. BH over 21 estimates shared by G and H",
            "472 MSCCR, 67/63/51 GSE100833, 64 IBDverse per grouping",
            qrows(pa[ix], ["context", "program"]),
            "GH_Blood_gut, GH_Matched_ranks, GH_Assayed_genes",
            "95% percentile intervals. Participants recur across visits and cell groupings.",
        )
    book.save()


def fig8():
    book = Book(8)
    add = book.add
    u = book.auditrow
    reg = c("regions")
    tr = c("transfer")
    sp = c("specificity")
    sm = c("sampling")
    ex = c("extent")
    for tbl0 in [tr, sp, sm]:
        bh(tbl0, "match_remote" if "match_remote" in tbl0 else None)
        se = (tbl0.hi - tbl0.lo) / (2 * 1.95996398454)
        same(stats.norm.sf(np.abs(tbl0.difference / se)) * 2, tbl0.p, rtol=1e-6, atol=1e-20)
    bh(ex)
    same(tr.same - tr.other, tr.difference, atol=1e-9)
    same(sm.left_auc - sm.right_auc, sm.difference, atol=1e-9)
    for r in sp.itertuples():
        z = tr[(tr.study == r.study) & (tr.match_remote == r.match_remote)].set_index("panel")
        same(z.loc[r.panel, "difference"] - z.loc["IFN", "difference"], r.difference, atol=1e-9)
    mark = np.where(
        reg.target.eq("Target region"), reg.scope.map({"All": "A", "Remission": "B"}), "Context"
    )
    add(
        "AB_MSCCR_AUROCs",
        tag(reg, mark),
        "Area under the ROC curve with 95% jackknife Wald intervals. Local refers to the target site, Other to a different site in the same person, Blood to matched blood. Any and Third provide context for G and H.",
    )
    z = tr.panel.isin(["IFN", "S100"]) & ~tr.match_remote
    add(
        "CD_AUROC_gaps",
        tag(tr, np.where(z, tr.panel.map({"S100": "C", "IFN": "D"}), "Family only")),
        "Same minus other site. BH over 15 contrasts per matching rule. support counts people with nonzero comparison weight. slot_pairs counts computational comparisons and does not represent sample size.",
    )
    y = sp.panel.eq("S100")
    add(
        "EF_Gap_differences",
        tag(sp, np.where(y, np.where(sp.match_remote, "F", "E"), "Family only")),
        "The same-site advantage for each readout minus the IFN advantage. BH over 10 contrasts per matching rule. Strict matching also fixes the comparison site.",
    )
    p1 = sm.left.str.startswith("Two") & ~sm.right.eq("Blood")
    add(
        "GH_Sampling",
        tag(
            sm, np.where(p1, sm.target.map({"Any region": "G", "Third region": "H"}), "Family only")
        ),
        "BH across 42 paired differences. Two is the maximum of two distinct sampled sites. Two others omits the target region. The MSCCR local versus other comparison in C and D uses CD_AUROC_gaps for cross-cohort BH, not this family.",
    )
    p2 = ex.model.eq("Adjusted")
    add(
        "IJ_Extent",
        tag(ex, np.where(p2, ex.study.map({"MSCCR": "I", "GSE100833": "J"}), "Family only")),
        "Multiple minus one active site, blood SD. The 16 HC3 model coefficients form one family. All models adjust for the number of measured sites.",
    )
    ag = (
        c("genes")
        .rename(columns={"requested": "target", "used": "measured"})
        .drop_duplicates("panel")[["panel", "target", "measured", "genes", "omitted"]]
        .copy()
    )
    ag.insert(0, "study", "MSCCR and IBDome")
    cd = c("cdgenes")
    cd = cd[cd.study.isin(["GSE100833", "GSE139179"])]
    assert len(ag) == 3 and len(cd) == 6
    add(
        "Panel_members",
        pd.concat([ag, cd]),
        "Short panels. A8/A9 uses two genes deliberately excluded from both response panels. CD300E was unavailable on GPL13158.",
        rel(C / "public/Clinical29_genes.tsv") + " and " + rel(C / "public/Clinical29_cdgenes.tsv"),
    )
    add(
        "Local_outcomes",
        pd.DataFrame(
            [
                ["MSCCR", "Local Nancy index ≥2", "GSE193677 and GSE186507"],
                [
                    "MSCCR remission",
                    "Same threshold at a visit with Mayo endoscopic subscore 0 in UC or total SES-CD <3 in CD",
                    "GSE193677 and GSE186507",
                ],
                [
                    "IBDome",
                    "Modified Naini–Cortina or Riley score above zero",
                    "IBDome endoscopic biopsies",
                ],
                ["GSE100833", "Source label of local involvement", "GSE100833"],
                ["GSE139179", "Regional SES-CD above zero", "GSE139179"],
            ],
            columns=["Study", "Activity definition", "Source"],
        ),
        "Each cohort retains its own definition of activity. MSCCR remission is nested within MSCCR.",
        W / "release/Methods_29.md",
    )
    for k, n in [
        ("A", "385 people, 926 regions, 259 active"),
        ("B", "111 people in remission, 263 regions, 40 active"),
    ]:
        u(
            k,
            "Microscopic activity at a target region",
            "AUROC estimates with 95% participant jackknife Wald intervals",
            n,
            "No test against 0.5. Local contrasts in C and D.",
            "AB_MSCCR_AUROCs, Local_outcomes",
            "Dashed line at 0.5 is a reference. One person may contribute more than one region.",
        )
    units = (
        "385 MSCCR, nested 111 in remission, 50 IBDome, 87 GSE100833 and 16 GSE139179 participants"
    )
    for k, lab in [("C", "S100"), ("D", "IFN")]:
        u(
            k,
            lab + " local minus remote AUROC",
            "Two-sided participant jackknife Wald test, BH across 15 contrasts per matching rule",
            units,
            qrows(tr[z & tr.panel.eq(lab)], ["study"]),
            "CD_AUROC_gaps, Panel_members, Local_outcomes",
            "Diagnosis and target anatomy are matched. Intervals are 95% Wald intervals.",
        )
    for k, strict in [("E", False), ("F", True)]:
        u(
            k,
            "S100 minus IFN AUROC gap",
            "Two-sided participant jackknife Wald test, BH across 10 contrasts per matching rule",
            units
            if not strict
            else "384, 107, 47, 87 and 16 people with comparison weight among 385, 111, 50, 87 and 16 eligible",
            qrows(sp[y & sp.match_remote.eq(strict)], ["study"]),
            "EF_Gap_differences, CD_AUROC_gaps",
            "F also matches the comparison region. Positive values favor S100. Intervals are 95% Wald intervals.",
        )
    for k, label, n in [
        ("G", "Any region", "385 participants, 111 in remission"),
        ("H", "Third region", "156 participants with 3 regions, 41 in remission"),
    ]:
        u(
            k,
            label + " activity, two sites versus one",
            "Two-sided participant jackknife Wald tests, BH across 42 sampling and compartment comparisons",
            n,
            qrows(sm[p1 & sm.target.eq(label)], ["scope", "panel"]),
            "GH_Sampling, AB_MSCCR_AUROCs",
            "All ordered site pairs enumerated. H omits the target-site RNA from both scores.",
        )
    for k, label, n in [
        ("I", "MSCCR", "193 people, 60 multiple and 133 single active regions"),
        ("J", "GSE100833", "51 people at week 6, 25 multiple and 26 single active regions"),
    ]:
        u(
            k,
            label + " adjusted blood score differences",
            "Two-sided t tests with HC3 regression errors, BH across 16 slope tests",
            n,
            qrows(ex[p2 & ex.study.eq(label)], ["panel"]),
            "IJ_Extent, Panel_members",
            "Multiple minus one active site. Additional adjustments include ileal sampling and study-specific covariates.",
        )
    book.save()


if __name__ == "__main__":
    for k in [5, 6, 7, 8, 9]:
        if len(sys.argv) == 1 or str(k) in sys.argv[1:]:
            globals()[f"fig{k}"]()
