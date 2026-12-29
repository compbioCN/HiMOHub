from style import *
from matplotlib.colors import LinearSegmentedColormap, Normalize

p = Page("S11", height=185)
raw = read("benchmark/observations")
first = raw[raw.rep == 0]
d = first[first.profile == "full"]
g = pd.read_json("benchmark/gold.jsonl", lines=True)
kinds = ["source", "effect", "pairs", "opposite", "omit", "missing"]
labs = ["Source", "Effect", "Pairs", "Reversal", "Omission", "Missing"]
profiles = ["literal", "lookup", "search", "full"]
names = ["Literal", "Lookup", "Sign search", "All tools"]
xs = np.arange(6)
ax = p.panel("A", (0, 0, 91, 62), "Internal test coverage", (21, 10, 6, 13))
u = g.explode("sources").groupby("kind").sources.nunique().loc[kinds]
m = g.groupby("kind").size().loc[kinds]
for z, offset, col, lab in [(m, -0.18, GOLD, "Tasks"), (u, 0.18, BLUE, "Projects")]:
    ax.barh(xs + offset, z, height=0.32, color=col, label=lab)
    for y, v in enumerate(z):
        ax.text(v + 0.6, y + offset * 1.45, str(v), va="center")
ax.set_yticks(xs, labels=labs)
ax.set_ylim(5.53, -0.53)
ax.set_xlim(0, 68)
ax.set_xlabel("Count")
legend(ax, "upper right")
ax = p.panel("B", (92, 0, 91, 62), "Tool dispatch", (22, 9, 6, 18))
routes = kinds[:-1] + ["unsupported"]
matrix = pd.crosstab(d.kind, d.route).reindex(index=kinds, columns=routes, fill_value=0)
matrix.to_csv("benchmark/routing.tsv", sep="\t")
ax.imshow(
    matrix,
    cmap=LinearSegmentedColormap.from_list("m", ["#FFFFFF", PAL[15]]),
    aspect="auto",
    vmin=0,
    vmax=20,
)
for i, j in np.ndindex(matrix.shape):
    val = matrix.iloc[i, j]
    ax.text(j, i, str(val), va="center", ha="center", weight="bold" if val else "normal")
for sp in ax.spines.values():
    sp.set_visible(False)
ax.set_yticks(xs, labels=labs)
ax.set_xticks(
    xs,
    labels=["Source", "Effect", "Pairs", "Reverse", "Omit", "Reject"],
    rotation=35,
    ha="right",
    rotation_mode="anchor",
)
ax.tick_params(length=0)
ax = p.panel("C", (0, 62, 91, 60), "Independent model refits", (18, 10, 6, 14))
b = bulk("replication")
for tag, col, lab in [
    ("dl", TEAL, "Lower limit"),
    ("dh", PURPLE, "Upper limit"),
    ("de", RED, "Effect"),
    ("dp", BLUE, "P value"),
]:
    arr = np.sort(b[tag].values * 1e15)
    ax.step(arr, 100 * np.arange(1, len(arr) + 1) / len(arr), c=col, lw=1.25, label=lab)
ax.set_ylim(0, 105)
ax.set_xlim(0, 5.25)
ax.set_ylabel("Cumulative tests (%)")
ax.set_xlabel("Absolute error (units of 1e−15)")
legend(ax, "center right")
ax = p.panel("D", (92, 62, 91, 60), "Source verification", (22, 10, 5, 14))
answers = [json.loads(x) for x in open("benchmark/answers.jsonl")]
ref = {x.task_id: set(x.sources) for x in g.itertuples()}
a = [(x["task"], set(x["answer"]["sources"])) for x in answers if x["profile"] == "full"]
res = pd.DataFrame(
    [
        dict(
            task=i,
            kind=g.loc[g.task_id == i, "kind"].iloc[0],
            matched=len(ref[i] & s),
            missing=len(ref[i] - s),
            extra=len(s - ref[i]),
        )
        for i, s in a
    ]
)
res.to_csv("benchmark/trace.tsv", sep="\t", index=False)
z = res.groupby("kind")[["matched", "missing", "extra"]].sum().loc[kinds]
assert z.extra.sum() == 0
ax.barh(xs, z.matched, color=TEAL, label="Matched", height=0.62)
ax.barh(xs, z.missing, left=z.matched, color=RED, label="Omitted", height=0.62)
for y, (n, v) in enumerate(zip(z.matched, z.matched + z.missing)):
    ax.text(v + 1.7, y, f"{n}/{v}", va="center")
ax.set_yticks(xs, labels=labs)
ax.set_ylim(5.6, -0.6)
ax.set_xlim(0, 116)
ax.set_xticks([0, 20, 40, 60, 80, 100])
ax.set_xlabel("Project citations")
legend(ax, "upper right")
ax = p.panel("E", (0, 122, 91, 63), "Reasons for no answer", (24, 16, 7, 14))
ab = first[first.status != "ok"].groupby(["profile", "status"]).size().unstack().reindex(profiles)
ab.to_csv("benchmark/nonanswers.tsv", sep="\t")
starts = np.zeros(4)
for key, col, tag in [
    ("absent", PURPLE, "Absent"),
    ("undercovered", GOLD, "Low coverage"),
    ("unsupported", PAL[11], "Rejected"),
]:
    vals = ab[key].values
    ax.barh(np.arange(4), vals, left=starts, color=col, height=0.62, label=tag)
    starts += vals
for i, z in enumerate(starts):
    ax.text(z + 1.6, i, str(int(z)), va="center")
ax.set_yticks(range(4), labels=names)
ax.set_ylim(3.5, -0.5)
ax.set_xlim(0, 115)
ax.set_xticks(np.arange(0, 101, 20))
ax.set_xlabel("Tasks without an estimate")
legend(ax, "lower center", bbox_to_anchor=(0.39, 1), ncol=3, handlelength=0.77, columnspacing=0.75)
ax = p.panel("F", (92, 122, 91, 63), "Local response time", (22, 10, 5, 14))
l = raw[raw.profile == "full"]
vals = [l[l.kind == k].latency_us.values / 1000 for k in kinds]
bp = ax.boxplot(
    vals,
    orientation="horizontal",
    positions=xs,
    widths=0.52,
    patch_artist=True,
    boxprops=dict(facecolor=PAL[15], lw=0.75),
    medianprops=dict(color="black", lw=1.3),
    flierprops=dict(marker="o", markersize=2.4, markeredgewidth=0, markerfacecolor=RED),
)
ax.set_yticks(xs, labels=labs)
ax.set_ylim(5.5, -0.5)
ax.set_xscale("log")
ax.set_xlim(min(min(a) for a in vals) * 0.77, max(1.1, max(max(a) for a in vals) * 1.3))
logticks(ax.xaxis, [0.01, 0.03, 0.1, 0.3, 1, 3, 10], ["0.01", "0.03", "0.1", "0.3", "1", "3", "10"])
ax.set_xlabel("Time per query (ms)")
p.save()
write(
    "S11",
    [
        (
            "freeze.py",
            "benchmark/gold.jsonl",
            "Each category contains 20 scripted English queries. Project counts are unique expected source identifiers within category. The answer key came from delimited data files and separate model refits. The test set was assembled internally and excludes the SLE example.",
        ),
        (
            "hub.py",
            "benchmark/routing.tsv",
            "Rows give query categories and columns indicate the tool selected with all features available. Four source queries used unsupported phrasing. Missing-data probes call the effect or pair tool to distinguish insufficient coverage from absent accessions.",
        ),
        (
            "verify.py",
            "bulk/replication.tsv",
            "Absolute differences from statsmodels refits of 1,576 coefficients using archived module scores, with paired or HC3 inference. Curves show the fraction at or below each discrepancy. The horizontal unit is one quadrillionth.",
        ),
        (
            "evaluate.py",
            "benchmark/trace.tsv",
            "Source identifiers are compared as sets for each query, then counted across tasks. Labels give matched and expected citations. The parser omitted four project identifiers. There were no additional project identifiers.",
        ),
        (
            "evaluate.py",
            "benchmark/nonanswers.tsv",
            "Absent means the accession or model was missing. Undercoverage means fewer than 80% of module genes were measured. Rejected includes unknown wording and unavailable tools. The complete configuration identified all 20 missing-data probes and rejected four answerable requests.",
        ),
        (
            "evaluate.py",
            "benchmark/observations.tsv",
            "Five shuffled repetitions per question were timed with an open local SQLite connection. Boxes show quartiles, median lines, whiskers to 1.5 IQR and outliers. Times include parsing and local calculations, excluding process startup, network and model inference. Every response digest was identical across repeats of the same task and configuration.",
        ),
    ],
)
