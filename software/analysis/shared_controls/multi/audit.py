"""Independent coefficient audit, secondary treatment analysis, benchmark against earlier bulk cohort tables."""

from hlib import *
import numpy as np
from scipy.stats import false_discovery_control, t as student

p3 = Path(os.getenv("HIMOHUB_STUDY_ATLAS", root.parent.parent / "study_atlas")).resolve()
meta = read("contrasts.tsv")
tab = read("evidence.tsv.gz")
src = {z["file_id"] for z in read("sources.tsv")}
assert len(set((r["contrast"], r["feature"]) for r in tab)) == len(tab) == 46649
assert all(z["file_id"] in src and len(z) == 20 for z in tab)
assert list(tab[0]) == list(
    next(csv.DictReader(gzip.open(p3 / "multi/evidence.tsv.gz", "rt"), delimiter="\t"))
)
by = {m["contrast"]: [z for z in tab if z["contrast"] == m["contrast"]] for m in meta}
assert len(by) == 14 and sum(map(len, by.values())) == len(tab)
errors = []
test_olink = []
dd = []
get = lambda name: np.loadtxt(local(name + ".tsv"), skiprows=1, delimiter="\t")
for label, tt in by.items():
    xy = get(label + "_X")
    y = get(label + "_Y")
    data = np.array([[float(r[k]) for k in ("p", "fdr", "effect", "lo", "hi", "se")] for r in tt])
    p, q, e, lo, hi, se = data.T
    assert np.isfinite(data).all() and all((lo <= e) & (e <= hi) & (se > 0))
    assert xy.shape[0] == y.shape[1] and y.shape[0] == len(tt)
    if label.startswith("GSE202011"):
        w = get(label + "_W")
        assert y.shape == w.shape and (w > 0).all()
        # Weighted partial regression after eliminating subject-specific intercepts.
        l, r = w[:, 0::2], w[:, 1::2]
        wpair = l * r / (l + r)
        est = ((y[:, 0::2] - y[:, 1::2]) * wpair).sum(1) / wpair.sum(1)
    else:
        est = np.linalg.lstsq(xy, y.T, rcond=None)[0][1, :]
    if label.startswith("PXD043901"):
        assert np.all(xy[::2, 1] == 0) and np.all(xy[1::2, 1] == 1)
        delta = y[:, 1::2] - y[:, ::2]
        assert np.allclose(est, delta.mean(1))
        for ff, b, val in zip(tt, est, y):
            loo = (b * 10 - val[1::2] + val[::2]) / 9
            d = val[1::2] - val[::2]
            dd.append(
                [
                    label,
                    ff["feature"],
                    ff["gene"],
                    b,
                    sum(d > 0),
                    sum(d < 0),
                    np.min(loo),
                    np.max(loo),
                    np.median(d),
                    d[2:].mean(),
                ]
            )
    if label.startswith("ALTRA"):
        # Restrict the influential-subject check to the complete primary panel hit.
        for i in np.flatnonzero(q < 0.05):
            a = y[i]
            loo = [
                np.linalg.lstsq(np.delete(xy, k, 0), np.delete(a, k), rcond=None)[0][1]
                for k in range(len(a))
            ]
            resid = np.linalg.lstsq(xy, a, rcond=None)[1][0]
            df = len(a) - xy.shape[1]
            se_ols = (np.linalg.inv(xy.T @ xy)[1, 1] * resid / df) ** 0.5
            test_olink.append(
                [
                    tt[i]["feature"],
                    tt[i]["gene"],
                    q[i],
                    est[i],
                    min(loo),
                    max(loo),
                    se_ols,
                    2 * student.sf(abs(est[i]) / se_ols, df),
                ]
            )
    errors.append(
        [
            label,
            len(tt),
            max(abs(est - e)),
            max(abs(false_discovery_control(p) - q)),
            max(abs((lo + hi) / 2 - e)),
        ]
    )
assert max(max(z[2:]) for z in errors) < 1e-9
write("fit_checks.tsv", "contrast n effect_abs_max BH_abs_max ci_midpoint_abs_max", errors)
write(
    "olink_sensitivity.tsv",
    "feature gene panel_fdr estimate leave_one_min leave_one_max ols_se ols_unadjusted_p",
    test_olink,
)
write(
    "lfq_sensitivity.tsv",
    "contrast feature gene estimate n_up n_down leave_one_min leave_one_max median_paired_difference excluding_P1_P2",
    dd,
)
panel = collections.defaultdict(lambda: collections.defaultdict(list))
for r in tab:
    if not r["modality"].startswith("MS_") or not r["gene"]:
        continue
    key = r["contrast"].split("_")[1]
    if key in ("Aggressive", "Chronic", "month1", "month6"):
        panel[r["gene"]][key].append(r)
matched = {
    g: {k: v[0] for k, v in z.items()}
    for g, z in sorted(panel.items())
    if len(z) == 4 and all(len(v) == 1 for v in z.values())
}
assert len(matched) == 20
out = []
for gene, vals in matched.items():
    # directional union of two intersection tests. Each conjunction uses the largest one-sided p.
    rr = [vals[k] for k in ("Aggressive", "Chronic", "month1", "month6")]
    sign = np.asarray([float(r["effect"]) for r in rr]) * np.array([-1, -1, 1, 1])
    twop = np.asarray([float(r["p"]) for r in rr])

    def one(s):
        return np.where(s > 0, twop / 2, 1 - twop / 2).max()

    pval = min(1, 2 * min(one(sign), one(-sign)))
    out.append(
        [
            gene,
            *[r["effect"] for r in rr],
            *[r["fdr"] for r in rr],
            int(min(sign) > 0 or max(sign) < 0),
            pval,
        ]
    )
pvals = np.array([r[-1] for r in out])
ix = np.argsort(pvals)
holm = np.empty_like(pvals)
holm[ix] = np.minimum(1, np.maximum.accumulate(pvals[ix] * np.arange(len(pvals), 0, -1)))
qvals = false_discovery_control(pvals)
write(
    "saliva_concordance.tsv",
    "gene aggressive chronic month1 month6 q_aggressive q_chronic q_month1 q_month6 opposite_direction p_conjunction bh20 holm20",
    ([*out[i], qvals[i], holm[i]] for i in ix),
)
c3 = sqlite3.connect((p3 / "HiMOHub_atlas.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
available = []
for gene in matched:
    for a in c3.execute(
        """select gene,project,contrast,modality,lineage,role,unit,n1,n0,effect,lo,hi,fdr from evidence
 where gene=? and disease_id='08.01' and category in ('bulk2','bulk3','single') order by project,contrast,lineage""",
        (gene,),
    ):
        available.append(a)
write(
    "saliva_vs_gingiva.tsv",
    "gene project contrast modality lineage role unit n1 n0 effect lo hi fdr",
    available,
)
# Spot and sample counts, no inflation of number of donors.
samples = read("spatial_qc.tsv")
counts = collections.Counter()
umi = collections.Counter()
coordinates = set()
for row in read("spatial_panel_spots.tsv.gz"):
    sid = row["gsm"]
    counts[sid] += 1
    umi[sid] += int(row["total_umi"])
    coordinates.add((sid, row["array_row"], row["array_col"]))
for r in samples:
    if r["project"] != "GSE202011":
        assert (int(r["retained"]), int(r["retained_umi"])) == (counts[r["gsm"]], umi[r["gsm"]])
assert len(coordinates) == sum(counts.values())
p = read("skin_pairs.tsv")
assert len(p) == 18 and set(collections.Counter(r["pair_id"] for r in p).values()) == {2}
t = read("skin_counts.tsv.gz")
for r in p:
    s = r["gsm"]
    assert sum(int(z[s]) for z in t) == int(
        next(x["retained_umi"] for x in samples if x["gsm"] == s)
    )
qc = dict(
    status="PASS",
    contrasts=len(by),
    measurements=len(tab),
    coefficient_max_error=max(x[2] for x in errors),
    bh_max_error=max(x[3] for x in errors),
    skin_spots=sum(int(x["n_spots"]) for x in p),
    oral_synovium_spots=len(coordinates),
    saliva_four_way_genes=len(out),
    saliva_bh=int(sum(qvals < 0.05)),
    saliva_holm=int(sum(holm < 0.05)),
)
Path("audit.json").write_text(json.dumps(qc, indent=2) + "\n")
print(qc)
