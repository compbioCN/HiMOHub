"""Independent within-person checks for the additional treatment time points in GSE157194."""

from stats import *
import hashlib

c = db("source_registry/source_registry.sqlite")
c.row_factory = sqlite3.Row
rows = [dict(v) for v in c.execute("select * from geo_samples where project='GEO/GSE157194'")]
s = {v["title"]: v for v in rows}
assert len(s) == len(rows) == 166
mask = {v["feature"]: v["gene"] for v in tsv("work/A823.map.tsv")}
path = Path(next(r["fn"] for r in tsv("plan.tsv") if r["model"] == "A823"))
values0 = []
ids = []
with gzip.open(path, "rt") as f:
    hdr = next(f).strip().split("\t")[1:]
    assert len(set(hdr)) == len(hdr) and set(hdr) == set(s)
    for t in f:
        gene, _, val = t.partition("\t")
        if gene in mask:
            ids.append(mask[gene])
            values0.append(np.fromstring(val, dtype=float, sep="\t"))
assert len(set(ids)) == len(ids) == len(mask)
A0 = np.stack(values0)
assert np.isfinite(A0).all() and A0.min() >= 0
D = (stats.rankdata(A0, axis=0) - 0.5) * 100 / len(mask)
x = {g: q for g, q in zip(ids, D) if g in targets}
for name, gg in sets.items():
    present = [g for g in gg if g in x]
    if len(present) >= 0.7 * len(gg):
        x[name] = np.mean([(x[g] - 50) * gg[g] for g in present], 0)
audit = []
res = []
paired = defaultdict(dict)
for j, title in enumerate(hdr):
    if not title.endswith("_m3"):
        continue
    donor, region = title[:-3].rsplit("_", 1)
    pre = donor + "_" + region + "_m0"
    if pre not in s:
        continue
    u = s[title]
    v = s[pre]
    assert u["donor_id"] == v["donor_id"] == donor
    assert u["time_raw"].startswith("3 months") and v["time_raw"].startswith("baseline")
    drug = u["treatment_raw"]
    assert drug in ("dupilumab", "cyclosporine")
    i = hdr.index(pre)
    paired[drug, region][donor] = (i, j)
    audit.append(
        dict(
            drug=drug,
            region=region,
            subject=hashlib.sha256(("GSE157194" + donor).encode()).hexdigest()[:20],
            before=v["sample_id"],
            after=u["sample_id"],
        )
    )
for drug in ["dupilumab", "cyclosporine"]:
    for region in ["AL", "AN", "AL_minus_AN"]:
        codes = region.split("_minus_")
        sub = sorted(set.intersection(*(set(paired[drug, c]) for c in codes)))
        assert len(sub) >= 5
        for name, z in x.items():
            if name not in features:
                continue
            yy = []
            for u in sub:
                changes = []
                for code in codes:
                    i, j = paired[drug, code][u]
                    changes.append(z[j] - z[i])
                yy.append(changes[0] - (changes[1] if len(changes) > 1 else 0))
            y = np.array(yy)
            res.append(
                dict(
                    project="GEO/GSE157194",
                    disease_id="06.02",
                    drug=drug,
                    region=region,
                    visit="month 3",
                    n=len(sub),
                    type="gene" if name in genes else "program",
                    feature=name,
                    **test(y),
                    **signs(y),
                )
            )
for kind in ["gene", "program"]:
    family = [r for r in res if r["type"] == kind]
    adj(family, n=6 * (104 if kind == "gene" else 9))
    print(
        kind,
        len(family),
        Counter((r["drug"], r["region"]) for r in family if r["q"] != "" and r["q"] < 0.05),
    )
out("extra_ad_members.tsv", audit)
out("extra_ad.tsv", res)
print(Counter((r["drug"], r["region"], r["n"]) for r in res))
for s in res:
    if s["type"] == "program" and s["q"] != "" and s["q"] < 0.05:
        print(s["drug"], s["region"], s["feature"], s["n"], s["effect"], s["q"])
