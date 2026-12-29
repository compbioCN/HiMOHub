from core import *
from himofig import *

page = Page("S44", 240)


def get(k):
    return pd.read_table(
        (
            P
            if (P / (k + ".tsv")).is_file()
            else Path(__file__).resolve().parents[2] / "regional_validation/follow/public"
        )
        / (k + ".tsv")
    )


def pan(k, title, left=18, top=14, bottom=13):
    i = ord(k) - 65
    return page.panel(k, (i % 3 * 61, i // 3 * 60, 61, 60), title, (left, top, 4, bottom))


def star(q):
    return "*" if q < 0.05 else ""


def legend(a, names, cols):
    for i, (name, c) in enumerate(zip(names, cols)):
        a.plot([], [], "os"[i], color=c, label=name, ms=5)
    a.legend(
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.03),
        borderaxespad=0,
        columnspacing=0.7,
        handlelength=0.7,
        borderpad=0.05,
    )


def setup(a, names):
    a.set_yticks(np.arange(len(names)), names)
    a.set_ylim(len(names) - 0.48, -0.52)
    a.tick_params(axis="y", length=0, pad=3)
    a.spines["left"].set_visible(False)
    for i in range(0, len(names), 2):
        a.axhspan(i - 0.46, i + 0.46, color="#EEF4FA", lw=0, zorder=-4)


def forest(a, sets, labels, xlim, ticks, xlabel, keys=(), cols=(BLUE, RED), scale=1):
    setup(a, labels)
    a.axvline(0, color="black", lw=0.65, ls=":", zorder=-2)
    a.set(xlim=xlim, xticks=ticks, xlabel=xlabel)
    if keys:
        legend(a, keys, cols)
    for i, (s, c) in enumerate(zip(sets, cols)):
        assert len(s) == len(labels)
        for j, r in enumerate(s.itertuples()):
            y = j + (0.2 * (i * 2 - 1) if len(sets) > 1 else 0)
            x, l, h = np.array([r.beta, r.lo, r.hi]) * scale
            a.plot([l, h], [y, y], lw=1.3, color=c)
            a.plot(x, y, "os"[i], color=c, ms=4.3)
            if r.q < 0.05:
                a.annotate(
                    "*", (h, y), xytext=(1, -2), textcoords="offset points", weight="bold", size=10
                )


labels = ["W6", "W22", "Anti-TNF"]
a = pan("A", "Gut segment history", 16)
setup(a, labels)
legend(a, ["Involved", "Clear"], [RED, BLUE])
for i, r in enumerate(get("region_history").itertuples()):
    x1, x2 = r.ref * 100, r.prev * 100
    a.plot([x1, x2], [i, i], color=PURPLE)
    a.plot(x1, i, "s", color=BLUE, ms=6)
    a.plot(x2, i, "o", color=RED, ms=6)
    a.text(
        (x1 + x2) / 2,
        i - 0.14,
        ("q < 0.001" if r.q < 0.001 else f"q = {r.q:.3f}"),
        ha="center",
        va="bottom",
    )
a.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], xlabel="Later involvement (%)")
rna = get("segment_RNA")
for key, prog, title in [("B", "Local", "Four-gene score"), ("C", "S100", "Myeloid score")]:
    a = pan(key, title, 16)
    s = rna[rna.predictor == prog + "_base"]
    forest(
        a,
        [s[~s.control], s[s.control]],
        labels,
        (-12, 36),
        [-10, 0, 10, 20, 30],
        "Involvement (pp)",
        ("Site", "+ Status"),
        (PURPLE, TEAL),
        100,
    )
a = pan("D", "Skin at follow-up", 24, 9, 10)
t = get("baseline_forecasts")
t = t[t.end == "Local"].copy()
order = t.sort_values(["week", "n"], ascending=[True, False]).study.unique()
v = t.pivot(index="study", columns="predictor", values="beta").loc[order, ["mu", "gap"]]
q = t.pivot(index="study", columns="predictor", values="q").loc[order, ["mu", "gap"]]
a.pcolormesh(
    np.arange(3),
    np.arange(8),
    v.values,
    vmin=-0.7,
    vmax=0.7,
    cmap=mpl.colors.LinearSegmentedColormap.from_list("t", ["#8AB6D6", "#FFFFFF", "#E5948E"]),
    edgecolor="white",
    lw=0.7,
)
for i, j in np.ndindex(v.shape):
    a.text(
        j + 0.5,
        i + 0.5,
        f"{v.iloc[i, j]:.2f}".replace("-", "−") + star(q.iloc[i, j]),
        ha="center",
        va="center",
    )
a.set_xticks([0.5, 1.5], ["Mean", "Gap"])
a.set_yticks(np.arange(7) + 0.5, order)
a.set_ylim(7, 0)
a.tick_params(length=0)
a.spines[:].set_visible(False)
a.axhline(5, color="black", lw=0.65)
prog = ["Local", "S100", "Early", "Tcell", "Joint", "Keratin"]
names = ["Four-gene", "Myeloid", "Early", "Cytotoxic", "Joint", "Keratin"]
a = pan("E", "Seven skin cohorts", 19)
t = get("pooled_skin").set_index("end")
forest(
    a,
    [t[t.predictor == k].loc[prog] for k in ["mu", "gap"]],
    names,
    (-0.31, 0.45),
    [-0.2, 0, 0.2, 0.4],
    "Pooled slope (SD)",
    ("Mean", "Gap"),
)
a = pan("F", "Residual skin signal", 19, 10)
t = get("active_gaps")
t = t[t.model == "Above keratin"].set_index("program").loc[prog[:-1]]
forest(a, [t], names[:-1], (-0.2, 0.84), [0, 0.3, 0.6], "Gap vs keratin (SD)", cols=[PURPLE])
a = pan("G", "Patient-level gut gap", 19)
t = get("gut_followup")
t = t[t.program == "Local"]
forest(
    a,
    [t[t.model == k] for k in ["Original", "Plus mean"]],
    ["Persistent", "New", "All"],
    (-36, 36),
    [-30, 0, 30],
    "Involvement (pp)",
    ("Base", "+ Mean"),
    (PURPLE, TEAL),
    100,
)
a = pan("H", "Other gut scores", 16)
t = rna[~rna.control]
forest(
    a,
    [t[t.predictor == k + "_base"] for k in ["Early", "Tcell"]],
    labels,
    (-17, 35),
    [-10, 0, 10, 20, 30],
    "Involvement (pp)",
    ("Early", "Cytotoxic"),
    (BLUE, RED),
    100,
)
a = pan("I", "Skin severity", 15)
t = get("severity")
forest(
    a,
    [t[t.predictor == k] for k in ["mu", "gap"]],
    ["PASI", "EASI"],
    (-1, 1.1),
    [-1, 0, 1],
    "Slope (SD)",
    ("Mean", "Gap"),
)
for k, study, txt in zip(
    "JKL",
    ["GSE201827", "GSE130588", "GSE140684"],
    ["Secukinumab, W12", "Dupilumab, W16", "Ustekinumab, W16"],
):
    a = pan(k, txt, 19)
    t = get("arm_gaps")
    t = t[t.study == study].set_index("program")
    forest(
        a,
        [t[t.arm != "Placebo"].loc[prog], t[t.arm == "Placebo"].loc[prog]],
        names,
        (-1.3, 2.35),
        [-1, 0, 1, 2],
        "Skin gap (SD)",
        ("Drug", "Placebo"),
        (TEAL, RED),
    )
page.save()
