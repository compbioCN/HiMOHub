from himofig import *
import qa_pdf, pickle
from scipy.stats import zscore

W = Path("paired")
x = pickle.load(open(W / "conditional_points.pkl", "rb"))
df = pd.read_table(W / "conditional.tsv", dtype={"project": str, "visit": str})
p = Page("S32", height=246)
legend = [
    "# IFN and S100 have distinct associations with T cell lineage and effector transcripts in paired biospecimens"
]
titles = ["Psoriasis", "Stable COPD", "Acute COPD"]
key = [("14509", "0"), ("148877", "D-07"), ("148871", "SCREENING")]


def cor(x, y):
    return x @ y / (len(y))


def res(a, b):
    return zscore(a - b * cor(a, b))


def qfmt(q):
    return "q < 0.001" if q < 0.001 else "q = %.3f" % q


for i, k in enumerate(key):
    z = df[(df.project == k[0]) & (df.visit == k[1])]
    for j in range(3):
        letter = string.ascii_uppercase[j * 3 + i]
        title = titles[i] + "  (n = " + str(len(x[k][0])) + ")" if j == 0 else titles[i]
        a = p.panel(letter, (61 * i, 60 * j, 61, 60), title, (13, 13, 3, 12))
        for ar, c, loc in zip(x[k], [BLUE, RED], ["Blood", "Local"]):
            I, S, T, E = zscore(ar).T
            u, v = [(zscore(I + S), T), (res(I, S), res(T, S)), (res(zscore(I + S), T), res(E, T))][
                j
            ]
            a.scatter(u, v, c=c, s=7, alpha=0.68, lw=0, label=loc)
            lim = np.array([u.min(), u.max()])
            a.plot(lim, lim * cor(u, v), c=c, lw=1.2)
        a.set_xticks([-2, 0, 2])
        a.set_yticks([-2, 0, 2])
        a.set_xlabel(["IFN + S100", "IFN | S100", "Inflammation | T"][j])
        a.set_ylabel(["T lineage", "T lineage | S100", "Effector | T"][j])
        r = z.iloc[[0, 5, 2][j]]
        a.text(0.5, 1.05, "Δr = %.2f, " % r.delta + qfmt(r.q), transform=a.transAxes, ha="center")
        if i == 0 and j == 0:
            a.legend(
                loc="best",
                markerscale=1.25,
                handlelength=0.5,
                frameon=True,
                facecolor="white",
                framealpha=0.89,
                edgecolor="none",
            )
    a = p.panel("JKL"[i], (61 * i, 180, 61, 66), titles[i], (19, 10, 4, 12))
    a.axvline(0, color="#8a8f94", ls="--", lw=0.7)
    for j, r in enumerate(z.itertuples()):
        c = TEAL if r.q < 0.05 else PURPLE
        a.plot([r.lo, r.hi], [j] * 2, c=c)
        a.plot([r.delta], [j], "o", c=c)
    a.set_xlim(-0.51, 1.9)
    a.set_xticks([0, 1])
    a.set_ylim(6.5, -0.5)
    a.set_yticks(range(7), ["T", "Eff.", "Eff. | T", "IFN", "S100", "IFN | S", "S | IFN"])
    a.set_xlabel("Local − blood (Δr)")
legend += [
    "**A–C** Paired samples at the first visit in E-MTAB-14509, GSE148877 and GSE148871. Blue denotes blood and orange denotes local skin or sputum. Each donor contributes one observation in each compartment. Lines give separate linear fits. Scores are standardized within compartment. The T lineage score averages measured genes among CD3D, CD3E, CD3G, TRBC1, TRBC2, CD2, CD247 and CD7. The IFN and S100 axis is defined in Fig. 4I.",
    "**D–F** IFN and T lineage after removing linear associations with the S100 score from both variables. Both sets of residuals are standardized. The vertical bar indicates adjustment.",
    "**G–I** Effector and inflammation scores after adjustment for the T lineage score. The effector score averages available GZMA, GZMB, GZMH, PRF1, GNLY, CCL5 and NKG7. These are tissue measurements. A change in a T cell marker score does not identify a specific cellular mechanism.",
    "**J–L** Paired differences in Pearson correlations, local minus blood, with 95% t intervals from the paired donor jackknife. Teal denotes BH q < 0.05 and purple higher q values. BH adjustment covered all 21 initial comparisons. The first three rows use the combined IFN and S100 axis versus T lineage (T), effector (Eff.) and effector adjusted for T lineage. The final four show IFN and S100 (S) versus T lineage, then partial correlations adjusted for the other program. The additional marker sets were examined after the cytotoxic program screen. These panels reuse the paired cohorts in Fig. 4I.",
]
p.save()
(p.dir / "Legend.md").write_text("\n\n".join(legend) + "\n")
print(qa_pdf.audit("S32", Path("output"))[0][:5])
