from helpers import *

# Direct displays of model coefficients are annotated from the fitted models.
# Additional descriptive plots get their own tests when an observational unit exists.
S, L, C, D = "218acb_blood", "cdabcf_blood", "0e5c75_ileum", "5e9d99_ileum"
rows = []


def add(panel, family, key, n, b, p, source):
    rows.append(
        dict(panel=panel, family=family, comparison=key, n=n, effect=b, pval=p, source=source)
    )


t = df("donors")
for key, k, c, score in [
    ("D", C, "T", "PF004"),
    ("E", C, "B", "PF004"),
    ("F", C, "MonoMac", "PF004"),
    ("J", S, "MonoMac.06", "C1Q"),
    ("K", L, "MonoMac.06", "C1Q"),
]:
    z = t[(t.p == k) & (t.cluster == c)]
    x = z.loc[z.dx != "Ref", score]
    y = z.loc[z.dx == "Ref", score]
    add(
        "F2" + key,
        "unpaired",
        k + " " + c + " " + score,
        len(z),
        x.median() - y.median(),
        st.mannwhitneyu(x, y).pvalue,
        "donors",
    )
for key, k in zip(["M", "N"], [C, D]):
    z = read("epithelial_scores.tsv.gz").query(
        'cluster=="Epithelial.10" and contrast=="CD" and p==@k'
    )
    a = st.rankdata(z.All)
    b = st.rankdata(z.DUOX)
    B = np.c_[np.ones(len(z)), (z.dx == "Ref").values]
    Y = np.c_[a, b]
    r = Y - B @ (np.linalg.pinv(B) @ Y)
    rho = st.pearsonr(*r.T).statistic
    p = 2 * st.t.sf(abs(rho) * np.sqrt((len(r) - 3) / (1 - rho * rho)), len(r) - 3)
    add("F2" + key, "goblet correlations", k, len(z), rho, p, "goblet_donors")
m = df("modules")
w = m.groupby(["modality", "lineage", "block"])[m.columns[4:]].median().reset_index()
for key, k in zip("FGHIJ", ["T", "MonoMac", "Endothelial", "Fibroblast", "Mural"]):
    z = w[w.lineage == k]
    by = z.groupby("modality")["score_" + k]
    add(
        "S2" + key,
        "conjunction",
        k,
        len(z),
        by.median().min(),
        max(st.wilcoxon(y, alternative="greater").pvalue for _, y in by),
        "specificity",
    )
for key, k in zip(["J", "K"], [C, D]):
    z = (
        df("matching")
        .query('p==@k and cluster=="Epithelial.10"')
        .pivot(index="pair", columns="program", values="effect")
    )
    r, p = st.spearmanr(z.PF030, z.E_DUOX)
    add("S4" + key, "matched correlations", k, len(z), r, p, "matching")
x = pd.DataFrame(rows)
x["q"] = x.groupby("family").pval.transform(bh)
put(x, "annotation_tests")
