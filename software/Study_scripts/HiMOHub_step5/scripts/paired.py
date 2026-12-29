from common5 import *
from scipy.stats import rankdata

L = {
    x["sample_id"]: x
    for x in rd(P2 / "design/samples.tsv")
    if x["job"] in ("PSO_tx_skin", "PSO_tx_blood")
}
names = {x["model"]: x for x in rd("therapy/models.tsv")}
m = defaultdict(dict)
score = {x["sample"]: x for x in rd(tmp / "common.tsv")}
for v in rd("therapy/patient_changes.tsv"):
    if v["model"] not in {"A" + str(i) for i in range(18, 26)}:
        continue
    r, h = L[v["before_sample"]], L[v["after_sample"]]
    assert (
        r["job"] == h["job"]
        and r["time"] == "0"
        and r["subject"] == h["subject"]
        and r["arm"] == h["arm"] == names[v["model"]]["drug"]
    )
    val = m[h["time"], v["program"], r["subject"], r["arm"]]
    key = r["job"][7:]
    assert key not in val
    val[key] = float(score[v["after_sample"]][v["program"]]) - float(
        score[v["before_sample"]][v["program"]]
    )
    val[key + "_model"] = v["model"]
    ch = 1 - float(h["pasi"]) / float(r["pasi"])
    assert val.get("improvement", ch) == ch
    val["improvement"] = ch
rows = [dict(week=t, program=p, token=dig(k), drug=w, **v) for (t, p, k, w), v in m.items()]
assert len(rows) == 1080 and all("blood" in v and "skin" in v for v in rows)
save("atlas/skin_blood.tsv", rows)
s = []
c = []
rng = np.random.default_rng(260718)
for (week, p), a in groups(rows, "week", "program").items():
    cols = ["skin", "blood", "improvement"]
    v = np.array([[r[k] for k in cols] for r in a])
    g = np.array([r["drug"] == "adalimumab" for r in a])
    assert len(g) == 60 and g.sum() == 28
    for key, u in [("combined", v), ("adalimumab", v[g]), ("ustekinumab", v[~g])]:
        B = u[:, 0] - u[:, 1]
        n = len(B)
        s.append(
            dict(
                week=week,
                program=p,
                group=key,
                n=n,
                skin=u[:, 0].mean(),
                blood=u[:, 1].mean(),
                **ci(B.mean(), B.std(ddof=1) / np.sqrt(n), n - 1),
            )
        )
    z = rankdata(v, axis=0)
    t1 = np.repeat(np.arange(60)[None, :], 20000, axis=0)
    for h in (g, ~g):
        z[h] -= z[h].mean(0)
        t1[:, h] = rng.permuted(t1[:, h], axis=1)
    z /= np.sqrt((z * z).sum(0))
    corr = z.T @ z
    for i, j in combinations(range(3), 2):
        b = corr[i, j]
        null = z[t1, j] @ z[:, i]
        c.append(
            dict(
                week=week,
                program=p,
                x=cols[i],
                y=cols[j],
                n=60,
                partial_rho=b,
                p=(1 + (abs(null) >= abs(b) - 1e-12).sum()) / 20001,
            )
        )
adjust(c)
adjust(s)
save("atlas/paired_tissue.tsv", s)
save("atlas/paired_cor.tsv", c)
for r in s:
    if r["week"] == "12" and r["group"] == "combined":
        print(r["program"], "%.2f %.2f %.2g" % (r["skin"], r["blood"], r["q"]))
for x in sorted(c, key=lambda r: r["q"]):
    if x["q"] < 0.05:
        print(x["program"], x["week"], x["x"], x["y"], "%.2f %.2g" % (x["partial_rho"], x["q"]))
