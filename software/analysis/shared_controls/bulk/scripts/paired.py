"""Exploratory cross-disorder concurrence. All tested mapped genes are retained."""

from common import *
from scipy.stats import false_discovery_control, binomtest, t
import json

w = Path(os.getenv("HIMO_WORK", "work"))
jobs = {x["contrast"]: x for x in read("contrasts.tsv")}
samples0 = read(w / "samples.tsv")
pair = []
for k, j in jobs.items():
    if j["role"] != "paired":
        continue
    v = {r["id"]: float(r["score"]) for r in read(w / (k + ".score.tsv"))}
    arm = lambda y: {
        r["pair"]: v[r["sample_id"]] for r in samples0 if r["contrast"] == k and r["arm"] == y
    }
    a = arm("case")
    b = arm("control")
    assert a.keys() == b.keys() and len(a) == int(j["n1"])
    d = np.asarray([a[i] - b[i] for i in a])
    n = len(d)
    assert (
        abs(d.mean() - float(j["score"])) < 1e-8
        and abs(d.std(ddof=1) / np.sqrt(n) - float(j["se"])) < 1e-8
    )
    pair.append(
        dict(
            contrast=k,
            unit=j["unit"],
            case=j["group1"],
            ref=j["group0"],
            n=n,
            n_pos=int((d > 0).sum()),
            n_neg=int((d < 0).sum()),
            n_tie=int((d == 0).sum()),
            median_change=np.median(d),
            mean_change=d.mean(),
            loo_min=(d.sum() - d.max()) / (n - 1),
            loo_max=(d.sum() - d.min()) / (n - 1),
            p_sign=binomtest(int((d > 0).sum()), int((d != 0).sum())).pvalue,
        )
    )
for r, fdr in zip(pair, false_discovery_control(np.array([r["p_sign"] for r in pair]))):
    r["sign_BH"] = fdr
write("paired_directions.tsv", pair)
main = dict(
    RAS="GSE37265__ulcer_paired",
    PSO="GSE30999__PSO_pair",
    AD="GSE121212__AD_pair",
    acne="GSE53795__acne_pair",
)
other = dict(PSO2="GSE121212__PSO_pair", acne2="GSE6475__acne_pair", PD="GSE23586__affected_paired")
write(
    "paired_design.tsv",
    [
        dict(
            analysis="intersection" if a in main else "extension",
            label=a,
            contrast=k,
            project=jobs[k]["project"],
            n_pairs=jobs[k]["n1"],
        )
        for a, k in {**main, **other}.items()
    ],
)
data = {}
for label, k in {**main, **other}.items():
    with gzip.open(w / (k + ".de.tsv.gz"), "rt") as f:
        data[label] = {r["symbol"]: r for r in csv.DictReader(f, delimiter="\t") if r["symbol"]}
    assert len(data[label]) == int(jobs[k]["n_mapped"])
common = sorted(set.intersection(*(set(data[i]) for i in main)))
hits = set(cols("select symbol from discovery where iut_bh<.05"))
panel = set(cols("select symbol from panel"))
out = []
for sym in common:
    signs = np.sign([float(data[k][sym]["effect"]) for k in main])
    direct = int(signs[0]) if len(set(signs)) == 1 else 0
    # Directional intersection-union tests, doubled to account for either direction.
    p = max(float(data[k][sym]["p"]) for k in main) if direct else 1.0
    d = dict(
        symbol=sym,
        direction=direct,
        iut_p=p,
        iut_bh="",
        discovery_cohort_panel=int(sym in panel),
        discovery_cohort_five=int(sym in hits),
    )
    for k in data:
        r = data[k].get(sym, {})
        for f in ["effect", "p", "fdr"]:
            d[k + "_" + f] = r.get(f, "")
    out.append(d)
for d, qval in zip(out, false_discovery_control(np.array([x["iut_p"] for x in out]))):
    d["iut_bh"] = qval
out.sort(key=lambda x: (x["iut_bh"], x["iut_p"], x["symbol"]))
write("paired_shared_genes.tsv", out)
sel = [x for x in out if x["iut_bh"] < 0.05]
stats = dict(
    genes=len(common),
    shared=len(sel),
    positive=sum(x["direction"] == 1 for x in sel),
    negative=sum(x["direction"] == -1 for x in sel),
    panel_overlap=sum(x["discovery_cohort_panel"] for x in sel),
    prior_five=[x["symbol"] for x in sel if x["discovery_cohort_five"]],
    extensions={},
)
for k in other:
    ok = [x for x in sel if x[k + "_effect"]]
    same = [x for x in ok if np.sign(float(x[k + "_effect"])) == x["direction"]]
    stats["extensions"][k] = dict(
        testable=len(ok),
        same_sign=len(same),
        same_sign_full_bh05=sum(float(x[k + "_fdr"]) < 0.05 for x in same),
    )
print(stats)
Path("logs/paired.json").write_text(json.dumps(stats, indent=2) + "\n")
# No pooled claims. Keep previously flagged sensitivity jobs visible.
pd = q(
    "select a.project,a.contrast,a.tissue,a.unit,a.n1,a.n0,b.effect,b.se,b.lo,b.hi,b.p,b.fdr from v_scores a join de b using(contrast) where b.symbol='SLC2A3' and a.disease_id='08.01' order by a.contrast"
)
for v in pd:
    v.update(
        batch="discovery_cohort",
        role="reported",
        note="GSE10334 and GSE16134 are overlapping"
        if v["project"] in ("GEO/GSE10334", "GEO/GSE16134")
        else "",
    )
for x in read("markers.tsv"):
    k = x["contrast"]
    j = jobs[k]
    if x["symbol"] != "SLC2A3" or j["disease_id"] != "08.01":
        continue
    v = {z: j[z] for z in ("project", "contrast", "tissue", "unit", "n1", "n0")}
    v.update({z: x[z] for z in ("effect", "se", "lo", "hi", "p", "fdr")})
    v.update(batch="shared_controls", role=j["role"], note=j["notes"])
    pd.append(v)
write("PD_SLC2A3.tsv", pd)
