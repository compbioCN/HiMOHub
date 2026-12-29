from programs import *
from scipy.stats import rankdata
import h5py, hashlib

p = Path(os.environ["SC_CACHE"])
old = next(r for r in rows(B / "analysis/summary.tsv") if r["job"] == "CD_ibdverse")["source"]
with h5py.File(p / "7f23ac.h5ad") as f:
    ds = set(f["obs/donor_id/categories"].asstr()[:])
    ss = set(f["obs/sample_id/categories"].asstr()[:])
e = set(x["sanger_sample_id"] for x in rows(p / "fb69bb"))
d = set(x["individual_id"] for x in rows(p / "fb69bb"))
x = list(rows("ibd/subset.tsv.gz"))
by = defaultdict(dict)
tot = Counter()
for a in x:
    by[a["donor"]][a["cell_type"]] = a
    tot[a["donor"]] += int(a["cells"])
base = {x["donor"] for x in rows(B / "analysis/CD_ibdverse/qc.tsv") if int(x["kept"]) >= 100}
overlap = len(base & {hashlib.sha256((old + "|" + x).encode()).hexdigest()[:20] for x in d})
print("prior_overlap", len(ds & d), len(ss & e), overlap)
l = "Goblet cells bottom villus"
out = []
for ch in ("Discovery", "Replication"):
    for ref in ["control", "uninflamed"]:
        for name in ("proportion", "main", "depth", "cell50", "rank"):
            m = []
            y = []
            for key, t in by.items():
                a = next(iter(t.values()))
                if a["cohort"] != ch or a["arm"] not in ("inflamed", ref) or tot[key] < 100:
                    continue
                z = t.get(l, {})
                n = int(z.get("cells", 0))
                u = int(z.get("umi", 0))
                if name != "proportion" and (n < (50 if name == "cell50" else 20) or u < 10000):
                    continue
                val = (
                    100 * n / tot[key]
                    if name == "proportion"
                    else np.log2(1 + 1e6 * float(z["SORBS1"]) / u)
                )
                m.append(
                    dict(
                        arm="case" if a["arm"] == "inflamed" else "control",
                        age=a["agebin"],
                        sex=a["sex"],
                        depth=np.log2(max(1, u) / max(n, 1)),
                    )
                )
                y.append(val)
            y = np.array(y)
            if name == "rank":
                y = 100 * (rankdata(y) - 0.5) / len(y)
            if name == "depth":
                g = np.array([b["arm"] == "case" for b in m], float)
                X = np.column_stack(
                    [
                        np.ones(len(m)),
                        g,
                        [a["depth"] for a in m],
                        [float(a["age"]) for a in m],
                        [a["sex"] == "male" for a in m],
                    ]
                )
                inv = np.linalg.inv(X.T @ X) @ X.T
                h = np.sum(inv.T * X, axis=1)
                b = (inv @ y)[1]
                se = np.linalg.norm((y - X @ (inv @ y)) * inv[1] / (1 - h))
                df = len(m) - 5
            else:
                b, se, df = fits(y[:, None], m, "age+sex")
                b, se = b[0], se[0]
            w = td.ppf(0.975, df) * se
            pv = td.sf(abs(b / se), df) * 2
            n1 = sum(a["arm"] == "case" for a in m)
            out.append(
                dict(
                    gene="SORBS1",
                    subtype=l,
                    cohort=ch,
                    reference=ref,
                    test=name,
                    n1=n1,
                    n0=len(m) - n1,
                    effect=b,
                    lo=b - w,
                    hi=b + w,
                    p=pv,
                )
            )
for x, q in zip(out, false_discovery_control([r["p"] for r in out])):
    x["bh_within_sensitivity"] = q
write("ibd/sensitivity.tsv", out)
Path("ibd/overlap.json").write_text(
    json.dumps(
        dict(
            current_samples=len(e),
            same_sample_in_multitissue=len(
                e & set(r["sanger_sample_id"] for r in rows(p / "3b89b4"))
            ),
            same_sample_in_cellxgene=len(e & ss),
            same_donor_in_cellxgene=len(d & ds),
            same_donor_in_old_model=overlap,
        ),
        indent=2,
    )
)
# Compare gingival CpGs on same probe and sign. Incommensurable scales remain separate.
a, b = [
    {x["probe"]: x for x in rows("methyl/evidence.tsv.gz") if x["contrast"] == k}
    for k in ("GSE173081_GPL21145", "GSE267170_GPL21145")
]
z = []
for t in sorted(set(a) & set(b)):
    i = a[t]
    j = b[t]
    assert i["gene"] == j["gene"]
    y = float(i["effect"])
    q = float(j["effect"])
    pv = max(float(i["p"]), float(j["p"])) if y * q > 0 else 1
    z.append(
        dict(
            gene=i["gene"], probe=t, region=i["region"], GSE173081_signal=y, GSE267170_beta=q, p=pv
        )
    )
for x, q in zip(z, false_discovery_control([r["p"] for r in z])):
    x["bh"] = q
write("methyl/gingiva.tsv", sorted(z, key=lambda x: x["p"]))
print(len(z), sum(x["bh"] < 0.05 for x in z))
