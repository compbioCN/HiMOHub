"""Create ID-free tables for download and human-readable program search."""

from transfer import *

p = get("pan.tsv")
t = get("transfers.tsv.gz").query("kind=='Full'")
r = get("replicated.tsv").query("kind=='Full'")
rows = []
for ff in dictionary.itertuples():
    k = ff.signature
    f = p[(p.kind == "Full") & (p.family == k)]
    u = p[(p.kind == "Unique") & (p.family == k)]
    z = t[t.family == k]
    val = lambda df, key: df[key].item() if len(df) else np.nan
    row = [
        ff.name,
        ff.theme,
        ff.representatives,
        z.idx.nunique(),
        z.block.nunique(),
        z.dx.nunique(),
        z.site.nunique(),
        val(f, "up_contexts"),
        val(f, "down_contexts"),
        val(f, "p"),
        val(f, "q"),
        len(U[k]),
        val(u, "q"),
    ]
    rows.append(row)
h = pd.DataFrame(
    rows,
    columns="name theme markers contrasts sources diagnoses compartments replicated_increases replicated_decreases pan_p pan_q unique_genes unique_pan_q".split(),
).sort_values(["pan_q", "name"])
put(h, "highlights.tsv")
v = get("reversals.tsv.gz")
v = v.query(
    "dx1=='02.02' and site1=='Colon' and dx2=='06.01' and site2=='Skin' and family=='PF060'"
).iloc[0]
w = get("trial.tsv").query("family=='PF060' and test=='controlled' and dx=='Sec'").iloc[0]
g = get("matched.tsv").query("family=='PF030' and other=='Epithelial'").iloc[0]
u = (
    get("gradient.tsv")
    .query("family=='PF068' and cell=='Epithelial' and test=='Uninflamed'")
    .iloc[0]
)
x = p.query("family=='PF068' and kind=='Full'").iloc[0]
f = pd.DataFrame(
    [
        [
            "S13A–D",
            x["name"],
            "Tissue signatures",
            "Replicated increases in nine diagnosis and site combinations across seven diagnoses.",
            x.p,
            x.q,
            "pan.tsv",
        ],
        [
            "S14E",
            u["name"],
            "Uninflamed ileum in Crohn disease",
            "Uninflamed epithelium scored 0.49 log2(CPM + 1) units above study references (40 vs 197 donors).",
            u.p,
            u.q,
            "gradient.tsv",
        ],
        [
            "S14H",
            g["name"],
            "Matched cell types in Crohn disease",
            "Inflamed versus uninflamed ileum showed a 0.80-unit larger fall in epithelial than in myeloid scores (37 vs 40 donors).",
            g.p,
            g.q,
            "matched.tsv",
        ],
        [
            "S14B",
            v["name"],
            "Ulcerative colitis and psoriasis",
            "The median source effect was +1.01 SD in UC colon and −1.14 SD in psoriatic skin.",
            v.p,
            v.q,
            "reversals.tsv.gz",
        ],
        [
            "S14D",
            w["name"],
            "Secukinumab versus placebo",
            "Week 12 change in lesional skin differed by +1.79 baseline SD between secukinumab and placebo (33 vs 22 participants).",
            w.p,
            w.q,
            "trial.tsv",
        ],
    ],
    columns="panel name context summary p q data".split(),
)
assert r.query("family=='PF068' and q<.05").dx.nunique() == 7
put(f, "findings.tsv")
assert len(h) == 85 and h.pan_q.lt(0.05).sum() == 11
for file, cols in [("results.tsv", "figure"), ("panels.tsv", "figure")]:
    assert set(get(file)[cols]) == {"S13", "S14"}
