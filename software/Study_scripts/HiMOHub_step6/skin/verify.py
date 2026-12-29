from data import *
import scipy, platform

rows = list(read("scores.tsv"))
ef = list(read("effects.tsv"))


def unique(rows, keys):
    return len(set(tuple(r[k] for k in keys) for r in rows)) == len(rows)


assert (
    len(rows) == len(samples)
    and unique(rows, ["source", "sample"])
    and unique(rows, ["source", "person", "site", "day"])
)
assert len(set(x["sample"] for x in samples if x["source"] in cohorts)) == sum(
    x["source"] in cohorts for x in samples
)
assert len(ef) > 100 and unique(ef, ["family", "source", "arm", "day", "program", "contrast"])
assert all(
    0 <= float(r["p"]) <= float(r["q"]) <= 1
    and float(r["low"]) <= float(r["effect"]) <= float(r["high"])
    for r in ef
)
assert all(
    float(r["cosine"]) >= 0.7
    and float(r["stability"]) >= 0.9
    and len(set(r["panel"].split(","))) == 30
    for r in read("programs.tsv")
)
assert min(int(r["n_genes"]) for r in read("coverage.tsv")) >= 24
assert all(0 < float(r[p]) < 100 for p in ["SK1", "SK2", "SK3", "SK4"] for r in rows)
assert max(int(r["n_supported"]) for r in read("sweep.tsv")) == 4
for k in cohorts + ae:
    a = sget(k)
    assert unique(a, ["column"])
    for field in ["arm", "pasi75", "dx"]:
        seen = {}
        for r in a:
            assert seen.setdefault(r["person"], r[field]) == r[field]
    a = [r for r in rows if r["source"] == k]
    g, x = get(k)
    for j in [0, len(a) // 2, len(a) - 1]:
        for p in read("programs.tsv"):
            score = sum(
                float(x[j, i]) for i, u in enumerate(g) if u in p["panel"].split(",")
            ) / sum(s in g for s in p["panel"].split(","))
            assert abs(score - float(a[j][p["program"]])) < 1e-5


def ids(k):
    return set(r["person"] for r in sget(k))


assert ids(ae[0]) == ids(ae[1]) and not ids(ae[2]) & ids(ae[0])
assert len(ids("137218") & ids("137220")) == 12
assert len(set(r["sample"].split("-")[0] for k in ae for r in sget(k))) == 111
for i in ids(ae[0]):
    assert (
        len(
            set(
                (r["arm"], r["pasi75"], r["sample"].split("-")[0]) for r in rows if r["person"] == i
            )
        )
        == 1
    )
assert all(r["day"] != "364" or r["arm"] != "Placebo" for r in ef)
tr = [r for r in rows if r["source"] in train and r["dx"] != "AD"]
assert len(tr) == 175 and len(set(r["person"] for r in tr)) == 120
summ = []
for k in cohorts + ae:
    a = sget(k)
    for dx in sorted(set(r["dx"] for r in a)):
        z = [r for r in a if r["dx"] == dx]
        per = set(r["person"] for r in z)
        sites = lambda s: set(r["person"] for r in z if r["site"] == s and r["day"] == "0")
        summ.append(
            dict(
                source=k,
                dx=dx,
                samples=len(z),
                n_people=len(per),
                paired_L0_N0=len(sites("L") & sites("N")),
                in_training=int(k in train and dx != "AD"),
            )
        )
save("summary.tsv", summ)
for p in ("SK1", "SK2", "SK3", "SK4"):
    z = defaultdict(dict)
    arm = {}
    for r in rows:
        if r["source"] != "201827" or r["day"] not in ["0", "84"] or r["site"] == "H":
            continue
        i = r["person"]
        z[i][r["site"] + r["day"]] = float(r[p])
        arm[i] = r["arm"]
    for c in ("L", "N", "L-N"):
        vals = {
            i: sum(
                (a[site + "84"] - a[site + "0"]) * weight
                for site, weight in zip(c.split("-"), [1, -1])
            )
            for i, a in z.items()
            if len(a) == 4
        }
        g = [
            np.array([v for i, v in vals.items() if arm[i] == drug])
            for drug in ["Secukinumab", "Placebo"]
        ]
        assert list(map(len, g)) == [33, 22]
        r = next(
            r
            for r in ef
            if r["family"] == "controlled"
            and r["program"] == p
            and r["contrast"] == ("d(L-N)" if "-" in c else "d" + c)
        )
        from scipy.stats import ttest_ind

        assert np.isclose(g[0].mean() - g[1].mean(), float(r["effect"])) and np.isclose(
            ttest_ind(*g, equal_var=False).pvalue, float(r["p"]), atol=1e-16
        )
q = dict(
    status="PASS",
    samples=len(samples),
    matrices=len(cohorts + ae),
    GSE=len(cohorts),
    ArrayExpress_projects=1,
    training_people=120,
    healthy_people_in_training=59,
    training_samples=len(tr),
    heldout_H_samples=sum(r["dx"] == "HC" and r["source"] not in train for r in rows),
    rank=5,
    n_programs=4,
    comparisons=len(ef),
    families=dict(Counter(r["family"] for r in ef)),
    randomized_complete=[33, 22],
    paired_tissue=[60, 12],
    python=platform.python_version(),
    numpy=np.__version__,
    scipy=scipy.__version__,
)
Path("qa.json").write_text(json.dumps(q, indent=2) + "\n")
print(q)
