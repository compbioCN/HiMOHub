from himofig import *
from matplotlib.colors import LinearSegmentedColormap

D = Path("convergence/public")
d = pd.read_table(D / "Bulk_pairs.tsv", dtype={"disease": str})
order = ["Early", "S100", "Tcell"]
h = d.pivot_table(index="disease", columns="outcome", values="delta")[order]
names = [
    "RA",
    "Sjögren",
    "SSc",
    "DM",
    "AAV",
    "CD",
    "UC",
    "MASH",
    "Asthma",
    "COPD",
    "Psoriasis",
    "IgAN",
    "OLP",
    "Sepsis",
]
p = Page("Modes", height=79)
a = p.panel("A", (0, 0, 60, 79), "By diagnosis", (21, 15, 13, 3))
cm = LinearSegmentedColormap.from_list("roles", [BLUE, "#ffffff", RED])
im = a.imshow(h, cmap=cm, aspect="auto", vmin=-0.8, vmax=0.8)
a.set_xticks([0, 1, 2], ["Early", "S100", "Cyt."])
a.xaxis.tick_top()
a.tick_params(axis="x", labelrotation=30)
a.set_yticks(
    range(len(h)), [f"{x} ({n})" for x, n in zip(names, d.groupby("disease").block.nunique())]
)
a.tick_params(axis="both", length=0, pad=2)
for i in a.spines.values():
    i.set_visible(False)
a.set_yticks(np.arange(0.5, 13, 1), minor=True)
a.set_xticks([0.5, 1.5], minor=True)
a.grid(which="minor", color="w", lw=0.6)
a.tick_params(which="minor", length=0)
b = p.sub((48, 30, 2, 32))
p.fig.colorbar(im, cax=b, ticks=[-0.8, 0, 0.8])
b.set_title("Δβ", size=9, weight="normal")
a = p.panel("B", (60, 0, 61, 79), "Tissue RNA (35 sources)", (13, 17, 4, 13))
a.axvline(0, c="k", ls=":", lw=0.7)
a.text(
    0.4,
    1.038,
    "CXCL8 / S100A12 minus\nCXCL9 / CXCL10",
    va="bottom",
    ha="center",
    transform=a.transAxes,
)
s = pd.read_table(D / "Bulk_tests.tsv").query('scope=="All"')
rng = np.random.default_rng(89)
for i, k in enumerate(order):
    q = d[d.outcome == k]
    r = s[s.outcome == k].iloc[0]
    a.scatter(q.delta, rng.uniform(-0.17, 0.17, len(q)) + 2 - i, c=TEAL, alpha=0.68, s=9, lw=0)
    a.errorbar(r.beta, 1.73 - i, xerr=r.beta - r.lo, fmt="o", c="k", ms=4, capsize=2)
    a.text(
        0.99,
        (2.34 - i + 0.5) / 3,
        "q < 0.001" if r.q < 0.001 else f"q = {r.q:.3f}",
        transform=a.transAxes,
        ha="right",
        va="center",
    )
a.set(
    ylim=(-0.5, 2.58),
    yticks=[0, 1, 2],
    yticklabels=["Cyt.", "S100", "Early"],
    xlabel="Slope difference",
)
a.set_xticks([-1, 0, 1])
a = p.panel("C", (121, 0, 62, 79), "S100 across settings", (19, 14, 4, 13))
a.axvline(0, c="k", ls=":", lw=0.7)
z = pd.read_table(D / "Tissue_differences.tsv").query('outcome=="S100"')
for j, (_, t) in enumerate(z.iterrows()):
    a.errorbar(
        t.beta, 2 - j, xerr=t.beta - t.lo, fmt="o", ms=5, c=[BLUE, RED, PURPLE][j], capsize=2
    )
    a.text(t.beta, 2.23 - j, "%.2f" % t.beta, ha="center", va="center")
a.set(
    yticks=[0, 1, 2],
    yticklabels=["Δ Skin", "UC", "CD"],
    ylim=(-0.5, 2.5),
    xticks=[0, 0.5, 1],
    xlim=(-0.11, 1.05),
    xlabel="Slope difference",
)
a.text(0.5, 1.04, "Joint q = 0.022", transform=a.transAxes, ha="center")
p.save()
