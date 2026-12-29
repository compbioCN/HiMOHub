from programs import *

dat = list(rows("ibd/subset.tsv.gz"))
genes = list(dat[0])[8:]
cases = defaultdict(list)
ns = Counter()
for x in dat:
    ns[x["donor"]] += int(x["cells"])
for x in dat:
    if ns[x["donor"]] >= 100 and int(x["cells"]) >= 20 and int(x["umi"]) >= 10000:
        cases[x["cell_type"], x["cohort"]].append(x)
allrows = []


def part():
    for (l, ch), a in sorted(cases.items()):
        for ref in ("control", "uninflamed"):
            b = [
                dict(x, arm="case" if x["arm"] == "inflamed" else "control")
                for x in a
                if x["arm"] in ("inflamed", ref)
            ]
            n1 = sum(x["arm"] == "case" for x in b)
            n0 = len(b) - n1
            if min(n0, n1) < 5:
                continue
            assert len(set(x["donor"] for x in b)) == len(b)
            matrix = np.array([[int(x[g]) for g in genes] for x in b])
            y = np.log2(1 + matrix * 1e6 / np.array([int(x["umi"]) for x in b])[:, None])
            try:
                ef, se, df = (
                    fits(y, b, "age+sex")
                    if "age" in b[0]
                    else fits(y, [dict(x, age=x["agebin"]) for x in b], "age+sex")
                )
            except AssertionError:
                continue
            if df < 3:
                continue
            for j, g in enumerate(genes):
                if se[j] < 1e-9 or (matrix[:, j] > 0).sum() < max(5, len(b) * 0.2):
                    continue
                bound = td.ppf(0.975, df) * se[j]
                yield dict(
                    gene=g,
                    subtype=l,
                    reference=ref,
                    cohort=ch,
                    n1=n1,
                    n0=n0,
                    effect=ef[j],
                    se=se[j],
                    lo=ef[j] - bound,
                    hi=ef[j] + bound,
                    p=td.sf(abs(ef[j] / se[j]), df) * 2,
                )


a = list(part())
for r, q in zip(a, false_discovery_control([x["p"] for x in a])):
    r["bh"] = q
write("ibd/effects.tsv.gz", a)
bykey = defaultdict(dict)
for r in a:
    bykey[r["gene"], r["subtype"], r["reference"]][r["cohort"]] = r
joint = []
for (g, l, ref), r in bykey.items():
    if len(r) != 2:
        continue
    i, j = r["Discovery"], r["Replication"]
    p = max(i["p"], j["p"]) if i["effect"] * j["effect"] > 0 else 1
    joint.append(
        dict(
            gene=g,
            subtype=l,
            reference=ref,
            discovery_n1=i["n1"],
            discovery_n0=i["n0"],
            replication_n1=j["n1"],
            replication_n0=j["n0"],
            discovery=i["effect"],
            replication=j["effect"],
            p=p,
        )
    )
for r, q in zip(joint, false_discovery_control([x["p"] for x in joint])):
    r["bh"] = q
write("ibd/consistent.tsv", sorted(joint, key=lambda x: x["p"]))
print(len(a), len(joint), sum(x["bh"] < 0.05 for x in joint))
