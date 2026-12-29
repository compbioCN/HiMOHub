from agg import *

a = Data("136831")
rows = list(read("431e20", header=True))
BC = vec("ba6d1c")
assert len(set(BC)) == len(rows) == len(BC) and np.array_equal(BC, [r[0] for r in rows])
geo = {}
for r in geos(a.pr):
    d = r["title"].split()[0]
    c = char(r)
    info = dict(label=c["disease"], age=int(c["age"]), sex=c["Sex"])
    if d in geo:
        assert geo[d] == info
    geo[d] = info
assert {r[7] for r in rows} == set(geo) and all(geo[r[7]]["label"] == r[6] for r in rows)
conv = dict(
    B="B",
    B_Plasma="Plasma",
    ILC_A="ILC",
    ILC_B="ILC",
    NK="NK",
    T="T",
    T_Cytotoxic="T",
    T_Regulatory="T",
    DC_Langerhans="DC",
    DC_Mature="DC",
    Macrophage="MonoMac",
    Macrophage_Alveolar="MonoMac",
    Mast="Mast",
    cDC1="DC",
    cDC2="DC",
    cMonocyte="MonoMac",
    ncMonocyte="MonoMac",
    pDC="DC",
    Fibroblast="Fibroblast",
    Myofibroblast="Fibroblast",
    Pericyte="Mural",
    SMC="Mural",
)
for r in rows:
    if r[3] in ("Endothelial", "Epithelial"):
        conv[r[4]] = r[3]
conv = {
    t: (l + "|" + t if l in ("Epithelial", "T", "MonoMac", "Fibroblast") else "Other")
    for t, l in conv.items()
}
feat = [tuple(r) for r in read("469307", header=True)]
print(len(feat), len(set(k for k, s in feat)), len(rows), flush=True)
a.add(
    "842124",
    ["469307", "431e20", "ba6d1c"],
    mtx("842124"),
    feat,
    [r[7] for r in rows],
    geo,
    [r[4] for r in rows],
    conv,
    "all",
    obs=([r[1] for r in rows], [r[2] for r in rows]),
    excluded=[r[3] == "Multiplet" for r in rows],
)
for cond, dx, lab in [
    ("COPD", "03.02", "chronic obstructive pulmonary disease"),
    ("IPF", "03.03", "idiopathic pulmonary fibrosis"),
]:
    a.save(
        cond + "_lung_geo",
        dx,
        lab,
        "whole lung",
        "Manuscript_Identity; exclude Multiplet; Control reference; shared controls",
        "age+sex",
        cond,
        "Control",
    )
