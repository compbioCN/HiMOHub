"""Exploratory preselected tissue comparisons. No fitting or sample-level pooling across studies."""

from base import *
import numpy as np, scipy.stats as st, math
from collections import Counter, defaultdict

out = Path("integration")
old = db(F / "HiMOHub_atlas.sqlite")
new = db(Path("assay_comparisons.sqlite"))
spec = {"RA": (77, 37), "CD": (947, 268), "UC": (1, 4), "PsO": (279, 1072), "PD": (30, 32)}


def bh(items, p="p", name="q"):
    if not items:
        return
    for x, q in zip(
        items, st.false_discovery_control(np.asarray([x[p] for x in items], dtype=float))
    ):
        x[name] = q


def data(c, n):
    a = list(
        c.execute("select gene,feature,effect,p,fdr from measurement where id=? and gene<>''", (n,))
    )
    cnt = Counter(x["gene"] for x in a)
    return {x["gene"]: x for x in a if cnt[x["gene"]] == 1}


def pr(e):
    return (
        max(x["p"] for x in e)
        if all(x["effect"] > 0 for x in e) or all(x["effect"] < 0 for x in e)
        else 1.0
    )


def lookup(n):
    return dict(old.execute("select *from comparison where id=?", (n,)).fetchone())


def getid(k):
    return new.execute("select id from comparison where contrast=?", (k,)).fetchone()[0]


design = []
mask = defaultdict(dict)
bulk = []
summ = []
for key, (n, m) in spec.items():
    i, j = lookup(n), lookup(m)
    assert i["disease_id"] == j["disease_id"] and i["project"] != j["project"]
    for c in [i, j]:
        design.append(
            dict(
                key=key,
                **{
                    x: c[x]
                    for x in (
                        "id",
                        "disease_id",
                        "contrast",
                        "project",
                        "tissue",
                        "n1",
                        "n0",
                        "unit",
                        "modality",
                        "notes",
                    )
                },
            )
        )
    a, b = data(old, n), data(old, m)
    rec = []
    for g in sorted(set(a) & set(b)):
        u, v = a[g], b[g]
        z = dict(
            dx=key,
            gene=g,
            model1=n,
            model2=m,
            effect1=u["effect"],
            effect2=v["effect"],
            p1=u["p"],
            p2=v["p"],
            q1=u["fdr"],
            q2=v["fdr"],
            p=pr([u, v]),
            direction=int(np.sign(u["effect"])) if u["effect"] * v["effect"] > 0 else 0,
        )
        mask[g][key] = z
        rec.append(z)
    bh(rec)
    bulk += rec
    summ.append(
        dict(
            dx=key,
            common=len(rec),
            same=sum(x["direction"] != 0 for x in rec),
            bh05=sum(x["q"] < 0.05 for x in rec),
            up=sum(x["q"] < 0.05 and x["direction"] == 1 for x in rec),
            down=sum(x["q"] < 0.05 and x["direction"] == -1 for x in rec),
        )
    )
write(out / "design.tsv", design)
write(out / "bulk.tsv.gz", bulk)
write(out / "summary.tsv", summ)
print(summ, flush=True)


def pc(d, drop=None):
    # Conservative partial conjunction for >=2 of the five diseases. Absent results are p=1.
    z = [v for k, v in d.items() if k != drop]
    up, down = [sorted([x["p"] for x in z if x["direction"] == s] + [1.0, 1.0])[1] for s in (1, -1)]
    return min(1.0, 2 * (len(spec) - int(drop != None) - 1) * min(up, down)), int(
        np.sign(down - up)
    )


pool = []
for g, d in sorted(mask.items()):
    if len(d) < 2:
        continue
    p, direction = pc(d)
    pool.append(
        dict(
            gene=g,
            measured=len(d),
            direction=direction,
            p=p,
            rep_up="|".join(k for k, v in d.items() if v["q"] < 0.05 and v["direction"] == 1),
            rep_down="|".join(k for k, v in d.items() if v["q"] < 0.05 and v["direction"] == -1),
            **{k + "_q": d[k]["q"] if k in d else "" for k in spec},
        )
    )
bh(pool)
for k in spec:
    for x in pool:
        p, d = pc(mask[x["gene"]], k)
        x["omit_" + k] = p if x["direction"] == d else 1.0
    bh(pool, "omit_" + k, "omit_" + k)
for x in pool:
    x["robust"] = int(x["q"] < 0.05 and max(x["omit_" + k] for k in spec) < 0.05)
pool.sort(key=lambda x: (-x["robust"], x["q"], x["p"], x["gene"]))
write(out / "shared.tsv.gz", pool)
selected = {x["gene"]: x for x in pool if x["q"] < 0.05}
print(
    "shared",
    len(pool),
    len(selected),
    sum(x["robust"] for x in pool),
    list(selected)[:10],
    flush=True,
)
if selected:
    write(out / "shared_hits.tsv", selected.values())
# Validation in a separate technology, never used to select bulk contrasts.
z1 = "GSE294965_SLE_vs_Cntrl_Glomerular"
z2 = "GSE263909_LN_vs_Control_Glomerular"
kidney = [data(old, 1139), data(new, getid(z1)), data(new, getid(z2))]
strict = {r["gene"]: r for r in rows("spatial/renal_strict.tsv.gz") if r["contrast"] == z1}
res = []
for g in sorted(set.intersection(*(set(x) for x in kidney))):
    e = [x[g] for x in kidney]
    d = strict.get(g)
    res.append(
        dict(
            gene=g,
            bulk=e[0]["effect"],
            xenium=e[1]["effect"],
            dsp=e[2]["effect"],
            p_bulk=e[0]["p"],
            p_xenium=e[1]["p"],
            p_dsp=e[2]["p"],
            p=pr(e),
            strict_xenium=d["effect"] if d else "",
            strict_p=d["p"] if d else "",
            strict_agreement=int(float(d["effect"]) * e[1]["effect"] > 0) if d else "",
            other_diseases=int(g in selected),
        )
    )
bh(res)
res.sort(key=lambda r: r["p"])
write(out / "kidney.tsv", res)
print(
    "kidney",
    len(res),
    sum(x["q"] < 0.05 for x in res),
    [(r["gene"], round(r["q"], 5)) for r in res[:5]],
    flush=True,
)
# Patient-level cell results annotated with original FDR, retaining negative results.
within = []
for n in (109, 110, 112, 185, 186, 1164, 220):
    d = lookup(n)
    v = data(old, n)
    dx = {"08.01": "PD", "06.01": "PsO", "02.02": "UC"}[d["disease_id"]]
    for g in sorted(set(v) & set(selected)):
        a = v[g]
        b = mask[g].get(dx)
        within.append(
            dict(
                gene=g,
                dx=dx,
                model=n,
                project=d["project"],
                tissue=d["tissue"],
                cell=d["lineage"],
                n1=d["n1"],
                n0=d["n0"],
                effect=a["effect"],
                fdr=a["fdr"],
                bulk_q=b["q"] if b else "",
                concordant_with_shared=int(a["effect"] * selected[g]["direction"] > 0),
                original_note=d["notes"],
            )
        )
if within:
    write(out / "cell_support.tsv", within)
# CpGs within TSS200/TSS1500 with one symbol. Within-gene Bonferroni before joint tests.
ann = {
    r["probe"]: r["symbol"]
    for r in rows("methyl/autosome.tsv")
    if r["region"] == "TSS" and "|" not in r["symbol"] and r["symbol"] != ""
}
link = []
for dx, k1, k2 in [
    ("PD", "GSE173081_GPL21145", "GSE267170_GPL21145"),
    ("CD", "GSE32146_GPL13534_CD", "GSE42921_GPL13534_CD"),
    ("UC", "GSE32146_GPL13534_UC", "GSE42921_GPL13534_UC"),
    ("PsO", "GSE73894_GPL13534", "GSE63315_GPL13534_baseline"),
]:

    def read(k):
        f = next(
            Path(d, "models", k + ".tsv.gz")
            for d in ("methyl", "more_methyl")
            if Path(d, "models", k + ".tsv.gz").exists()
        )
        return {
            r["probe"]: (float(r["effect"]), float(r["p"])) for r in rows(f) if r["probe"] in ann
        }

    a, b = read(k1), read(k2)
    tmp = defaultdict(list)
    for t in sorted(set(a) & set(b)):
        g = ann[t]
        p = max(a[t][1], b[t][1]) if a[t][0] * b[t][0] > 0 else 1.0
        tmp[g].append((p, t))
    for g, l in tmp.items():
        if dx not in mask.get(g, {}):
            continue
        p, t = min(l)
        p = min(1, p * len(l))
        q = mask[g][dx]
        link.append(
            dict(
                dx=dx,
                gene=g,
                probe=t,
                n_probes=len(l),
                model1=k1,
                model2=k2,
                meth1=a[t][0],
                meth2=b[t][0],
                rna_direction=q["direction"],
                p_meth=p,
                p_rna=q["p"],
                p=max(p, q["p"]),
                inverse=int(a[t][0] * b[t][0] > 0 and a[t][0] * q["direction"] < 0),
                shared=int(g in selected),
            )
        )
bh(link)
link.sort(key=lambda x: (x["q"], x["p"]))
write(out / "rna_methyl.tsv.gz", link)
print(
    "rna_meth",
    len(link),
    Counter(r["dx"] for r in link if r["q"] < 0.05),
    [(r["gene"], round(r["q"], 5)) for r in link[:4]],
    flush=True,
)
if any(x["q"] < 0.05 for x in link):
    write(out / "rna_methyl_hits.tsv", (r for r in link if r["q"] < 0.05))
ol = []
for dx in ("CD", "UC"):
    v = list(
        new.execute(
            "select feature,effect,se,p,fdr from measurement where id=?",
            (getid("IBDome_" + dx + "_nonIBD"),),
        )
    )
    for x in v:
        g = x["feature"].split("|")[-1]
        if dx in mask.get(g, {}):
            q = mask[g][dx]
            ol.append(
                dict(
                    dx=dx,
                    assay=x["feature"],
                    gene=g,
                    protein=x["effect"],
                    protein_q=x["fdr"],
                    rna_direction=q["direction"],
                    p_rna=q["p"],
                    p_protein=x["p"],
                    p=max(q["p"], x["p"]) if q["direction"] * x["effect"] > 0 else 1.0,
                )
            )
bh(ol)
write(out / "serum.tsv", ol)
print("olink", len(ol), sum(x["q"] < 0.05 for x in ol), flush=True)
