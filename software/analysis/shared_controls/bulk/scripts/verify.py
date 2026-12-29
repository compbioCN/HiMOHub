"""Independent Python score check and duplicate review. No clinical attributes exported."""

from common import *
from scipy.stats import rankdata, false_discovery_control
import json
from itertools import combinations
from sel import *

w = Path(os.getenv("HIMO_WORK", "work"))
jobs = read("contrasts.tsv")
ids = read("membership.tsv")
assert len(ids) == sum(int(r["n1"]) + int(r["n0"]) for r in jobs)
assert len(jobs) == 64 and len(set(x["project"] for x in jobs)) == 40
assert (
    np.max(
        abs(
            false_discovery_control(np.array([r["p"] for r in jobs], float))
            - np.array([r["q"] for r in jobs], float)
        )
    )
    < 1e-10
)
for name in ("contrasts.tsv", "markers.tsv", "membership.tsv", "registry.tsv"):
    assert list(read(name)[0]) == list(read(p3 / "bulk" / name)[0]), name
with gzip.open("evidence.tsv.gz") as f, gzip.open(p3 / "bulk/evidence.tsv.gz") as g:
    assert next(f) == next(g)


def numeric(g):
    with gzip.open(w / f"{g}.gz", "rt") as f:
        if g in arrays:
            for l in f:
                if l.startswith("!series_matrix_table_begin"):
                    break
        h = next(f).strip().split("\t")[1:]
        a = [l.strip().split("\t") for l in f if l and not l.startswith("!")]
        return (
            [s.strip('"') for s in h],
            [r[0].strip('"') for r in a],
            np.array([row[1:] for row in a], float),
        )


h, gn, m = numeric(224044)
dups = []
for a, b in combinations(range(len(h)), 2):
    d = abs(m[:, a] - m[:, b])
    if np.sum(d) <= 2:
        dups.append(
            dict(
                sample1=h[a],
                sample2=h[b],
                n_features=len(d),
                equal=int((d == 0).sum()),
                sum_abs=int(d.sum()),
            )
        )
assert len(dups) == 2
p2_gsm = {r["sample_id"] for r in read(p2 / "design/samples.tsv")}
same = []
for x, y in [(112366, 207022), (87466, 92415)]:
    A = {r["donor_id"] for r in samples(x) if r["donor_id"]}
    B = {r["donor_id"] for r in samples(y) if r["donor_id"] and r["sample_id"] in p2_gsm}
    M = {r["sample_id"] for r in ids}
    V = {r["donor_id"] for r in samples(x) if r["donor_id"] and r["sample_id"] in M}
    same.append(
        dict(
            source="GSE" + str(x),
            previous="GSE" + str(y),
            source_labeled=len(A),
            prev_labeled=len(B),
            matches=len(A & B),
            matches_used=len(B & V),
        )
    )
panel = {r["symbol"]: int(r["direction"]) for r in read(p2 / "design/frozen_panel.tsv")}
all_map = read(w / "array_map.tsv")
test = []
for g in [23586, 37265, 33774, 53795, 6475]:
    subjobs = [j for j in jobs if j["project"] == "GEO/GSE" + str(g)]
    ann = {x["feature"]: x["symbol"] for x in all_map if x["platform"] == subjobs[0]["platform"]}
    h, gn, m = numeric(g)
    if g in (23586, 33774, 6475):
        m = np.log2(1 + m)
    sy = collections.defaultdict(list)
    for i, key in enumerate(gn):
        if key in ann:
            sy[ann[key]].append(i)
    vals = np.stack([np.median(m[ix, :], axis=0) for ix in sy.values()])
    for j in subjobs:
        k = j["contrast"]
        use = [r for r in ids if r["contrast"] == k]
        which = [h.index(r["sample_id"]) for r in use]
        assert [int(r["col"]) for r in use] == [x + 2 for x in which]
        a = vals[:, which]
        b = a.var(axis=1, ddof=1) > 1.0e-12
        Z = a[b]
        keys = list(np.array(list(sy))[b])
        R = rankdata(Z, axis=0)
        score = (
            np.mean(
                [
                    ((R[keys.index(s)] - 0.5) / len(keys) - 0.5) * d
                    for s, d in panel.items()
                    if s in keys
                ],
                axis=0,
            )
            * 100
        )
        idx = np.array([r["arm"] == "case" for r in use])
        stored = {r["id"]: float(r["score"]) for r in read(w / (k + ".score.tsv"))}
        ind = max(abs(score[i] - stored[x["sample_id"]]) for i, x in enumerate(use))
        theta = score[idx].mean() - score[~idx].mean()
        gene = Z[keys.index("SLC2A3")]
        beta = gene[idx].mean() - gene[~idx].mean()
        (target,) = [
            r for r in read("markers.tsv") if r["contrast"] == k and r["symbol"] == "SLC2A3"
        ]
        err = max(abs(theta - float(j["score"])), abs(beta - float(target["effect"])), ind)
        assert err < 1e-8, (g, err)
        test.append(dict(contrast=k, n=len(which), score=theta, SLC2A3_effect=beta, max_error=err))
write("array_score_checks.tsv", test)
# Repeat shared-gene intersection with a direct, separately implemented BH.
z = read("paired_shared_genes.tsv")
net = []
for r in z:
    sign = {np.sign(float(r[x + "_effect"])) for x in ["RAS", "PSO", "AD", "acne"]}
    net.append(
        max(float(r[x + "_p"]) for x in ["RAS", "PSO", "AD", "acne"]) if len(sign) == 1 else 1
    )
p = np.array(net)
order = np.argsort(p)
q0 = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
assert np.max(abs(q0 - np.array([r["iut_bh"] for r in z], float)[order])) < 1e-10
report = dict(
    status="PASS",
    arrays_rechecked=len(test),
    max_abs_error=max(x["max_error"] for x in test),
    GSE224044_close_columns=dups,
    donor_label_overlap=same,
    shared_genes_n=int((q0 < 0.05).sum()),
    shared_genes_tested=len(z),
)
Path("logs/verify.json").write_text(json.dumps(report, indent=2) + "\n")
print(report)
