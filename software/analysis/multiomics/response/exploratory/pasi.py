from paired14 import *

X, P, G, U, C = pickle.load(open("paired14.pkl", "rb"))
panel, sel = pickle.load(open("pairs.pkl", "rb"))
for k in ["A20", "A21", "A28", "A29", "A1049", "A1050", "A1051"]:
    if k in ("A20", "A21"):
        d = arms[k == "A21"]
        x = X[d, "skin", 12] - X[d, "skin", 0]
        t = 1 - P[d, "skin", 12] / P[d, "skin", 0]
        b = t >= 0.75
        print(k, sum(b == sel[k].reindex(b.index)))
    else:
        x = panel[k][-1]
        b = sel[k].reindex(x.index) == 1
    print(k, "responders", sum(b), len(b), end=" ")
    for g in ["PF036", "PF006", "PF075", "PF079", "PF004", "PF060", "PF011", "PF068"]:
        if g in x:
            v = x[g]
            t = stats.ttest_ind(v[b], v[~b], equal_var=False)
            print(g[-2:], "%.1f %.3f" % (v[b].mean() - v[~b].mean(), t.pvalue), end=" ")
    print()
for d in arms:
    for w in times:
        cn = "PF036"
        z = G[d, "skin", w] - G[d, "skin", 0]
        imp = 1 - P[d, "skin", 12] / P[d, "skin", 0]
        print(d, w, z[U[cn]].corrwith(imp, method="spearman").round(2).to_dict())
print("sc")
x = pd.read_table("../../program_families/atlas/cluster_score.tsv", index_col=0)
for g in ["PF036", "PF075", "PF079", "PF068", "PF011", "PF006"]:
    print(g, x[g].sort_values(ascending=False).head(7).round(2).to_dict())
