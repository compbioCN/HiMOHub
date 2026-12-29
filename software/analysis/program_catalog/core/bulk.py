from info import *
from scipy.stats import false_discovery_control

d = read(R / "tissue/data/transfers.tsv.gz").query("in_model==True")
d = d[d.assay != "normalized"].copy()
d["p"] = d.p.astype(float)
d["assay"] = np.where(d.assay.eq("array"), "array", "rna")
s = []
for k, t in d.groupby(["family", "dx", "site"]):
    if t.assay.nunique() < 2:
        continue
    assert len(t) == t.block.nunique()
    r = []
    for sign in [1, -1]:
        v = t.p.where(t.effect * sign > 0, 2 - t.p) / 2
        rr = v.groupby(t.assay).agg(["min", "size"])
        r.append((rr["min"] * rr["size"]).max())
    s.append(
        [
            *k,
            *(t.groupby("assay").effect.mean().tolist()),
            min(1.0, min(r) * 2),
            1 if r[0] <= r[1] else -1,
        ]
    )
q = pd.DataFrame(s, columns=["family", "dx", "site", *sorted(d.assay.unique()), "pc", "common"])
q["cross_q"] = false_discovery_control(q.pc)
t = read(R / "tissue/data/transfers_joint.tsv")
t = t.merge(q, on=["family", "dx", "site"], how="left")
t["lead"] = t.family.map(read(D / "families.tsv").set_index("signature").lead)
save(t, "tissue_platform.tsv")
print(len(q), sum(t.cross_q < 0.05))
print(t[t.cross_q < 0.05].groupby(["lead"]).size().nlargest(12))
print(t[t.q < 0.05].groupby(["site"]).size().nlargest(12))
print(t[t.cross_q < 0.05].head(7).to_string(index=False))
print(t.query("q<.05").groupby(["family"]).direction.nunique().nlargest(10))
y = read(R.parent / "program_discovery/evaluation/bulk/comparisons.tsv")
d = read(R / "tissue/data/transfers.tsv.gz").query("in_model==True").copy()
y.idx = y.idx.astype(str)
d.idx = d.idx.astype(str)
y = y.merge(d[["idx", "project"]].drop_duplicates(), on=["idx", "project"])
d = d.merge(
    y[["idx", "project", "reference_label"]],
    how="left",
    on=["idx", "project"],
    validate="many_to_one",
)
d["label"] = d.reference_label.map(
    {"明示健康": "healthy", "来源标注正常": "study", "来源标注对照": "study"}
)
d = d.dropna(subset=["label"]).copy()
d["p"] = d.p.astype(float)
s = []
for k, t in d.groupby(["family", "dx", "site"]):
    if t.label.nunique() != 2:
        continue
    assert len(t) == t.block.nunique()
    r = []
    for sign in [1, -1]:
        v = t.p.where(t.effect * sign > 0, 2 - t.p) / 2
        rr = v.groupby(t.label).agg(["min", "size"])
        r.append((rr["min"] * rr["size"]).max())
    s.append(
        [
            *k,
            *(t.groupby("label").effect.mean().tolist()),
            min(1.0, min(r) * 2),
            1 if r[0] <= r[1] else -1,
        ]
    )
q = pd.DataFrame(s, columns=["family", "dx", "site", "healthy", "study", "p_ref", "common_ref"])
q["ref_q"] = false_discovery_control(q.p_ref)
q = q.merge(readx("tissue_platform.tsv"), on=["family", "dx", "site"])
save(q, "controls.tsv")
both = q[
    (q.ref_q < 0.05)
    & (pd.to_numeric(q.cross_q, errors="coerce") < 0.05)
    & (q.common_ref == pd.to_numeric(q.common, errors="coerce"))
]
print("controls", len(q), sum(q.ref_q < 0.05), len(both), both.groupby("lead").size().nlargest(6))
print(both.groupby(["dx", "site"]).size())
