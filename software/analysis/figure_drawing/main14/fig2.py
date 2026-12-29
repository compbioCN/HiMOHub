from base import *

q = WorkbookData(2)
old = r / "program_catalog" / "discovery"
c = get(u, "Family_summary")
meta = get(l, "catalog").set_index("signature")
f = get(a, "catalog")
fs = f[f.stability >= 0.8].reset_index(drop=True)
assert (
    len(f),
    len(fs),
    f.project.nunique(),
    f.block.nunique(),
    f.groupby(["p", "cluster"]).ngroups,
) == (5337, 5048, 43, 40, 980)
assert ((len(fs) ** 2 - fs.block.value_counts().pow(2).sum()) // 2) == 12116403
f["stable_idx"] = f.id.map(pd.Series(fs.index, index=fs.id))
f["family"] = f.id.map(get(a, "membership").set_index("id").family)
f["program"] = f.family.map(meta.short)
pairs = rd(a / "pairs.tsv.gz")
edges = pairs.query("overlap>=6 and sim>=.20 and q<.05").copy()
assert len(edges) == 19944
genes = get(u, "Consensus_genes")
assert len(genes) == 1370
eq(genes.votes / genes.sources, genes.share)
heads = names_in(u.parent / "figure.py", "heads")
gene = "CXCL8 IL1B CCL3 S100A12 VCAN S100A8 IL1R2 TPST1 IFI44L CXCL9 CXCL10 CD3D GZMB PRF1 C1QB LUM COL1A2 TOP2A MKI67 ICAM1 TNFAIP2".split()
dots = genes.pivot(index="short", columns="gene", values="share").loc[heads, gene].reset_index()
q.add(
    "A",
    "A | Dot areas",
    dots,
    u / "Consensus_genes.tsv",
    "Relative dot areas, in display order. Share of contributing sources voting for a retained gene. A blank denotes absence from the consensus list.",
)
q.raw(
    "A",
    "A | Consensus genes",
    u,
    "Consensus_genes",
    "All memberships. Each source votes once per gene for its 30 highest-ranked genes. Share is votes divided by sources. Weight breaks voting ties.",
)
q.raw(
    "A, C",
    "AC | Factor catalogue",
    a,
    "catalog",
    "All 5,337 factors. p here is the stratum code. n denotes donor pseudobulks, k the chosen NMF rank. stable_idx is the zero-based factor index in the graph. Blank family means no retained membership.",
    f.rename(columns={"p": "stratum"}),
)
q.add(
    "A",
    "A | Network edges",
    edges,
    a / "pairs.tsv.gz",
    "i and j refer to stable_idx. Overlap ≥6, cosine similarity ≥0.20. pval is the larger upper-tail hypergeometric P. BH denominator 12,116,403 cross-source pairs. The candidate screen required ≥4 shared genes.",
)


def native(file):
    t = (
        get(old, file)
        .query('kind=="Full"')
        .drop(columns=["kind", "diagnosis"], errors="ignore")
        .copy()
    )
    t["name"] = t.family.map(meta.name)
    t["short"] = t.family.map(meta.short)
    bh(t)
    return t


pan = native("pan")
t = native("replicated")
assert len(pan) == 77 and len(t) == 2629
eq(pan.set_index("family").q.sort_index(), meta.bulk_pan_q.dropna().sort_index())
hits = pan.query("q<.05").sort_values("q")
assert len(hits) == 11 and (hits.direction == 1).all()
eq(
    pan.set_index("family").up_contexts.sort_index(),
    t.assign(hit=t.q.lt(0.05) & t.direction.eq(1)).groupby("family").hit.sum(),
)
t["setting"] = t.set_index(["dx", "site", "name"]).index.map(
    get(l, "tissue").set_index(["dx", "site", "name"]).setting
)
assert not t.setting.isna().any()
tissue = rd(old / "transfers.tsv.gz").query('kind=="Full"').drop(columns=["diagnosis", "kind"])
tissue["family_name"] = tissue.family.map(meta.name)
bh(tissue)
don = get(r / "program_catalog" / "program", "pc_disease")
don["short"] = don.program.map(meta.short)
bh(don, "pval")
assert len(don) == 3034 and don.q.lt(0.05).sum() == 10
assert len(set(hits.short) & set(don.loc[don.q < 0.05, "short"])) == 2
hits = hits[["family", "short", "up_contexts", "p", "q"]].copy()
hits["diamond"] = hits.short.isin(don.loc[don.q < 0.05, "short"])
q.add(
    "B",
    "B | Plotted programs",
    hits,
    old / "pan.tsv",
    "Counts of disease–site pairs with replicated increases, plus separate cross-system P and BH q. Diamonds identify programs also meeting donor-level recurrence.",
)
q.raw(
    "B",
    "B | Bulk programs",
    old,
    "pan",
    "Full signatures. Directional partial conjunction over ≥3 diagnoses, ≥3 disease systems and ≥2 anatomical regions. Up and down tests combined by doubling the smaller P. BH across 77.",
    pan,
)
q.raw(
    "B",
    "B | Bulk contexts",
    old,
    "replicated",
    "Context tests of recurrence across ≥2 independent sources. Direction 1 for an increase and −1 for a decrease or tie. BH across 2,629 tests. Case and ref count model units.",
    t,
)
q.add(
    "B",
    "B | Bulk contrasts",
    tissue,
    old / "transfers.tsv.gz",
    "Case minus reference in standardized units with two-sided P and 95% t intervals. Paired t or HC3 regressions. Within context and source only the largest contrast entered recurrence.",
)
q.raw(
    "B, C",
    "BC | Donor recurrence",
    r / "program_catalog" / "program",
    "pc_disease",
    "Disease-excluded gene votes. Max of directional partial-conjunction P values for two diagnoses and two sources, doubled for two directions. BH across 3,034 tests. A significant pair places a diamond on that program.",
    don,
)
mat = get(u, "Program_activity")
nm = names_in(u.parent / "figure.py", "names")
assert mat.z.isna().sum() == 36 and len(mat) == 2805
labels = "T NK ILC B Plasma HSPC MK RBC MNP DC Neu Eos Baso Mast MG Astro Nrn OPC Oligo Glia CM Mural EC Fib Ste Adip Chon Odon Meso Mel Hep Chol Epi".split()
rows = mat.lineage.unique()
raw = mat.pivot(index="short", columns="lineage", values="score").loc[c.short, rows]
z = mat.pivot(index="short", columns="lineage", values="z").loc[c.short, rows]
eq(z, raw.sub(raw.mean(axis=1), axis=0).div(raw.std(axis=1, ddof=0), axis=0), 1.0e-5)
display = z.clip(-1.3, 3).rename(columns=dict(zip(rows, labels))).reset_index()
display.insert(0, "plotted_label", [nm.get(t, t) for t in c.short])
q.add(
    "C",
    "C | Heat map",
    display,
    u / "Program_activity.tsv",
    "Plotted z scores in order, clipped to −1.3 to 3. The right half starts at row 44 of the data. Empty cells have no eligible profiles.",
)
q.add(
    "C",
    "C | Class key",
    pd.DataFrame(
        dict(
            label=labels,
            lineage=rows,
            full_name=[
                get(l, "lineage").drop_duplicates("class").set_index("class").at[k, "label"]
                for k in rows
            ],
        )
    ),
    l / "lineage.tsv",
    "Abbreviations used on both blocks of the heat map. MK includes platelets and megakaryocytes.",
)
q.raw(
    "C",
    "C | Unclipped scores",
    u,
    "Program_activity",
    "Each n counts eligible cell and nuclear profiles for the program and class. Score is the profile-weighted class mean. Standardization uses observed classes with population SD.",
)
q.raw(
    "A, B, C",
    "ABC | Program key",
    u,
    "Family_summary",
    "All 85 families in plotted order. cell_BH lists significant donor-level cell tests. bulk_pan_q is the cross-system BH-adjusted P. Missing values are untested or unsupported, as applicable.",
)
q.check(
    "A",
    "Program discovery",
    "Upper-tail hypergeometric overlap, larger of two P values. BH over 12,116,403 cross-source factor pairs.",
    "980 fits, 5,337 factors, 5,048 stable, 19,944 edges, 85 families, 1,370 memberships",
    "Each retained edge P and q in A | Network edges. No test on the dot areas.",
    "program_families/atlas/pairs.tsv.gz and cellular_landscape/programs/public/Consensus_genes.tsv",
    "43 projects from 40 sources. Top 30 genes, ≥6 shared, cosine ≥0.20 and q < 0.05.",
)
q.check(
    "B",
    "Tissue and donor recurrence",
    "Directional partial conjunction. Double the smaller directional P, capped at 1. Independent BH families.",
    "2,629 bulk context tests, 77 bulk program tests. 3,034 donor program–population tests.",
    "IFN tissue P = 8.69010792125e−14, q = 6.69138309936e−12. Full values on B and BC sheets.",
    "program_catalog/discovery/pan.tsv, replicated.tsv and program_catalog/program/pc_disease.tsv",
    "11 bulk programs and 10 donor pairs from 4 programs. IFN and S100 met both criteria.",
)
q.check(
    "C",
    "Program expression by cell class",
    "Descriptive z score. Bold and diamond annotations inherit tests from B.",
    "85 × 33 entries, 36 unavailable",
    "No additional test. See B | Bulk programs and BC | Donor recurrence.",
    "cellular_landscape/programs/public/Program_activity.tsv",
    "Scores weight clusters by measured profiles. All untruncated means, n and z values are provided.",
)
q.write()
