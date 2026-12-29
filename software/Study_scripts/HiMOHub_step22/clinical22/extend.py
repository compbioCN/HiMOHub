from measure import *
import json
from inspect_meta import m

per = pd.read_pickle(Q / "deltas.pkl")
# Cross-organ pairs with identical genes and expression scales held at baseline.
skinfeatures = pd.read_table(SK / "public/Trajectory_genes.tsv")
features = pd.read_table(P / "Recovery_genes.tsv")
ff = pd.concat([skinfeatures, features[features.used]])
ff.study = ff.study.str[3:]
allgenes = {**pd.read_pickle(SK / "private/genes.pkl"), **pd.read_pickle(Q / "genes.pkl")}


def rescore(studies_used, progs):
    rb = {}
    common = {
        p: sorted(
            set.intersection(
                *[
                    set(f.split("|"))
                    for f in ff[(ff.program == p) & ff.study.isin(studies_used)].genes
                ]
            )
        )
        for p in progs
    }
    for k in studies_used:
        g = allgenes[k]
        a = scores[k].rename(columns={"week": "visit"}).copy() if k in scores else studies[k].copy()
        assert a.index.equals(g.index)
        b = a.visit == 0
        for p, gg in common.items():
            u = g[gg]
            z = (u - u[b].mean()) / u[b].std(ddof=0)
            assert z.notna().all().all() and len(gg) > 0
            s = z.mean(axis=1)
            a[p] = (s - s[b].mean()) / s[b].std(ddof=0)
        rb[k] = a
    return rb, common


nonjoint = [k for k in per if scope(k) in ["Skin", "Gut"]]
commons = ["Stress", "Cytotoxic", "Effector", "Tcell", "IFN", "Myeloid"]
r, cp = rescore(nonjoint, commons)
a, b = rescore(["287022", "201827"], names)
out(
    [
        dict(scope=c, program=k, genes="|".join(g), count=len(g))
        for c, x in [("Gut and skin", cp), ("Fat and skin", b)]
        for k, g in x.items()
    ],
    "shared_genes",
)
solutions = {}
for k, t in r.items():
    if k in skin:
        q = t[~t.ref & t.who.isin(skin[k]["Change"].index)]
        begin = q[q.visit == 0].set_index("who")
        end = q[q.visit == (16 if dx(k) == "AD" else 12)].set_index("who")
        assert len(begin) == len(end) == len(per[k])
        s = end[commons] - begin[commons]
    else:
        u, v = pair(k, t, visits[k])
        s = (v[commons] - u[commons]).groupby("who").mean()
    solutions[k] = s


def cont(t):
    v = t[commons].copy()
    for k in commons[1:]:
        v[k + " minus Stress"] = t[k] - t.Stress
    return v


x = []
for typ, z in [("Full", per), ("Common", solutions)]:
    for grp, keys in [
        ("Gut and skin", nonjoint),
        ("Gut", [i for i in nonjoint if scope(i) == "Gut"]),
        ("Skin", list(skin)),
    ]:
        c = pd.DataFrame({k: cont(z[k]).mean() for k in keys}).T
        for p, y in c.items():
            x.append(
                dict(
                    group_set=grp,
                    scale=typ,
                    program=p,
                    people=sum(len(z[k]) for k in keys),
                    positive=int((y > 0).sum()),
                    **test(y),
                )
            )
z0 = out(x, "epithelium")
print(z0.query('group_set=="Gut and skin"').round(4).to_string(index=False))
# Test each within-person tissue difference. Do not double-count the two tissues.
d = a["201827"]
d["arm"] = d.arm.replace({"Secukinumab": "Active"})
d["site"] = "skin"
assert (
    d.groupby("who")
    .arm.first()
    .loc[a["287022"].who.unique()]
    .equals(a["287022"].groupby("who").arm.first().loc[a["287022"].who.unique()])
)
frows = []
matched = {}
for arm in ["Active", "Placebo"]:
    pairs = {}
    for k, q in a.items():
        init, end = pair(k, q, 12, arm)
        pairs[k] = [h.reset_index().set_index("who")[names] for h in [init, end]]
    ids = pairs["201827"][0].index.intersection(pairs["287022"][0].index)
    print(arm, len(ids))
    ops = {}
    for lab, k in [("Skin", "201827"), ("Fat", "287022")]:
        pre, post = pairs[k]
        ops[lab] = add((post - pre).loc[ids])
    ops["Skin minus fat"] = ops["Skin"] - ops["Fat"]
    for tissue, grid in ops.items():
        for prog, b1 in grid.items():
            frows.append(dict(tissue=tissue, program=prog, arm=arm, **test(b1)))
    matched[arm] = ops
pd.to_pickle(matched, Q / "fat.pkl")
for tissue in ops:
    for prog in ops[tissue]:
        frows.append(
            dict(
                tissue=tissue,
                program=prog,
                arm="Active vs placebo",
                **diff(*[matched[k][tissue][prog] for k in ["Active", "Placebo"]]),
            )
        )
d0 = out(frows, "fat", "arm")
print(
    d0.query('q<.12 or (tissue=="Skin minus fat" and program in @core)')
    .round(4)
    .to_string(index=False)
)
# Donor matching between the ileum and rectum records in the same trial.
z = m[m.project == "GEO/GSE207022"]
q = studies["112366"]
h = z.merge(q[q.visit == 0], left_on="donor_id", right_on="who").merge(q[q.visit == 8], on="who")
assert h.donor_id.is_unique and h.arm_x.eq("Placebo").equals(h.treatment_raw.eq("Placebo IV"))
h["healing"] = h.characteristics_json.map(lambda s: json.loads(s)[-1].split(": ")[-1])
print(pd.crosstab(h.arm_x, h.healing))
pd.to_pickle(h, Q / "healing.pkl")
