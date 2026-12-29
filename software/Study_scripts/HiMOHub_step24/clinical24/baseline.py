"""Baseline-adjusted and individual constituent checks, preserving the patient linkage."""

from model import *

df = pd.read_pickle(Q / "paired.pkl")
m, y = pd.read_pickle(Q / "data.pkl")
t = scores(y.loc[m.location != "Ctrl"])
members = pd.read_table(O / "Clinical24_markers.tsv").set_index("marker").components
genes = members.Mediators.split("|")
extra = z(y.loc[t.index, genes]).set_axis(df.index)
df = df.join(extra)
stg = df.xs("M0I", level=1)
mo = df.xs("M6", level=1)
q = mo.index.intersection(stg.index)
stg = stg.loc[q]
mo = mo.loc[q]
rows = []
gaps = []
for k in ["any", "moderate", "ileal"]:
    a = mo.assign(group=mo[k])
    adj = ["female", "smoker", "antiTNF"]
    for t1 in t:
        x = a.assign(baseline=stg[t1])
        rows += contrast(
            x, mo[[t1]], adj + ["baseline"], dict(endpoint=k, model="Conditional", tissue="Month 6")
        )
    for site, v in [
        ("Inflamed", stg[genes]),
        ("Month 6", mo[genes]),
        ("Endoscopy vs inflamed", mo[genes] - stg[genes]),
    ]:
        gaps += contrast(a, v, adj, dict(endpoint=k, model="Adjusted", tissue=site))
a = save(rows, "baseline", ["endpoint"])
b = save(gaps, "genes", ["endpoint"])
print(a[a.marker.eq("Mediators") | a.q.lt(0.06)].round(3).to_string(index=False))
print(b[b.endpoint == "any"].round(3).to_string(index=False))
u = []
for location, orig in df.groupby(level="location"):
    for k, r in [("All", orig), ("i0", orig[~orig["any"]]), ("Recurrence", orig[orig["any"]])]:
        u.append(
            dict(
                tissue=location,
                condition=k,
                people=len(r),
                women=int(r.female.sum()),
                smokers=int(r.smoker.sum()),
                antiTNF=int(r.antiTNF.sum()),
            )
        )
save(u, "sample_counts")
