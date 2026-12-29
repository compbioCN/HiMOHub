from grid import *
import itertools

z = (
    pd.read_table(D / "donors.tsv")
    .query('mode=="Adjusted" and h==1 and group in ["lesion","reference"]')
    .pivot(index=["src", "donor", "label"], columns="group", values="r")
)
s = pd.read_table(D / "sections.tsv").drop_duplicates("sec")
z["delta"] = z.lesion - z.reference
dd = z.delta.unstack()
diagnosis = s[s.src.str.startswith("Skin")].groupby(["src", "donor"]).dx.first()
dd = dd.join(diagnosis)
table(dd.reset_index(), "skin_donor")
rows = []
for a, b in itertools.combinations([labels[k] for k in together], 2):
    xx = (dd[a] - dd[b]).dropna()
    if len(xx) > 4:
        rows.append(dict(first=a, second=b, **summary(xx)))
w = pd.DataFrame(rows)
w["q"] = st.false_discovery_control(w.p)
table(w, "SkinContrast")
print(w.query('first=="IFN"').round(5).to_string(index=False))
print(dd.groupby("dx")[["IFN", "S100", "Stress"]].agg(["mean", "size"]))
print(sum((dd.IFN > 0) & (dd.Stress < 0)))
s = s[s.group.isin(["lesion", "reference"])]
t = s.groupby(["src", "donor", "group"]).n.max().unstack()
v = dd.query('dx=="PSO"').IFN
pk = (v - v.median()).abs().sort_values().index[0]
print(pk, s[s.donor.eq(pk[1])].to_string(index=False))
table(
    s[s.donor == pk[1]]
    .sort_values("n", ascending=False)
    .drop_duplicates("group")[["sec", "n", "group", "dx"]],
    "SkinMap",
)
v = pd.read_table(D / "donors.tsv").query('mode=="Adjusted" and group in ["disease","lesion"]')
c = v.groupby(["h", "label"]).r.agg(["mean", "sem", "size"]).reset_index()
table(c, "Radii")
print(c[c.label.isin(["IFN", "Complement", "Stress", "Early"])].round(3).to_string(index=False))
table(
    pd.DataFrame(
        [
            dict(program=labels[k], full_name=F[F.key == k].program.iloc[0], rank=j + 1, gene=g)
            for k in G
            for j, g in enumerate(G[k])
        ]
    ),
    "GridGenes",
)
