"""Exploratory Olink partial-program summaries at patient scale."""

from common import *
import openpyxl, io, tarfile


def sheet(x):
    w = openpyxl.load_workbook(x, read_only=True, data_only=True)
    try:
        return list(w.worksheets[0].values)
    finally:
        w.close()


def num(x):
    try:
        return float(x)
    except:
        return np.nan


path = next(
    z["path"]
    for z in rows(root / "source_registry/tables/manifest.tsv")
    if z["name"] == "OLINKdata.tar"
)
with tarfile.open(path) as h:
    q, d = [
        sheet(io.BytesIO(h.extractfile("Olink_396.10_" + s + ".xlsx").read()))
        for s in ("data", "originalsamplekey")
    ]
sample = {(r[2], r[5]): q[0].index(r[1]) for r in d[1:]}
groups = {r[2]: r[6:] for r in d[1:]}
assert len(groups) == 17 and len(sample) == 34 and all(groups[r[2]] == r[6:] for r in d[1:])
ids = sorted(k for k in groups if groups[k][0] in ("remission", "non-remission"))
case = np.array([groups[k][0] == "remission" for k in ids])
drug = np.array([groups[k][1] == "Adalimumab" for k in ids])
assert len(ids) == 16 and sum(case) == 10
genes = [
    r[0].split("_")[0] if re.fullmatch("[A-Za-z0-9.-]+_OID[0-9]+", r[0]) else "" for r in q[1:]
]
cnt = Counter(genes)
pre, post = [
    np.array([[num(r[sample[k, t]]) for k in ids] for r in q[1:]]) for t in ("pre", "post")
]
good = (np.isfinite(pre + post).all(1)) & (pre.std(1, ddof=1) > 1e-5)
ix = {g: i for i, g in enumerate(genes) if good[i] and g in ss and cnt[g] == 1}
X = np.c_[np.ones(len(case)), case, drug]
out = []
u = []
m = []
for k, gs in programs.items():
    members = [g for g in gs if g in ix]
    m.append(
        dict(
            program=k,
            n_mapped=len(members),
            panel_coverage=len(members) / len(gs),
            genes="|".join(members),
        )
    )
    if len(members) < math.ceil(len(gs) * 0.25):
        continue
    w = [ix[g] for g in members]
    mu = pre[w].mean(1)[:, None]
    sd = pre[w].std(1, ddof=1)[:, None]
    S0 = (pre[w] - mu) / sd
    St = (post[w] - mu) / sd
    for tag, Y, A in [
        ("remission_baseline", S0, pre[w]),
        ("remission_change", St - S0, post[w] - pre[w]),
    ]:
        y = Y.mean(0)
        b = test(y, X)[0]
        raw = test(A.mean(0), X)[0]
        bad = [test(np.delete(Y, j, axis=0).mean(0), X)[0]["beta"] for j in range(len(w))]
        out.append(
            dict(
                program=k,
                contrast=tag,
                n1=sum(case),
                n0=sum(~case),
                n_mapped=len(w),
                group1_mean=y[case].mean(),
                group0_mean=y[~case].mean(),
                **b,
                NPX_beta=raw["beta"],
                gene_loo_min=min(bad),
                gene_loo_max=max(bad),
            )
        )
    for i, id0 in enumerate(ids):
        u.append(
            dict(
                program=k,
                subject=hashlib.sha256(("ra7_" + str(id0)).encode()).hexdigest()[:16],
                remission=int(case[i]),
                adalimumab=int(drug[i]),
                baseline=S0[:, i].mean(),
                after=St[:, i].mean(),
            )
        )
adjust(out)
write("ra_coverage", m)
write("ra_olink", out)
write("ra_scores", u)
print(len(out), sum(r["q"] < 0.05 for r in out))
