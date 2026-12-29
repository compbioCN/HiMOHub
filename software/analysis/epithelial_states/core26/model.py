"""Recovery coordinates. Fit separate weights in each training organ set."""

from paired import *
from scipy.spatial.distance import cosine
from itertools import combinations

axes = ["Inflammatory decline", "Matrix shift"]
epi = ["Keratin decline", "Barrier change"]


def fit(train):
    c = np.array([v[common].cov().to_numpy() for v in train.values()])
    c = c / np.trace(c, axis1=1, axis2=2)[:, None, None]
    w, L = np.linalg.eigh(c.mean(axis=0))
    L = pd.DataFrame(L[:, ::-1][:, :2], index=common, columns=axes)
    if L.loc[["Adhesion", "Myeloid"], axes[0]].mean() > 0:
        L[axes[0]] *= -1
    if L.loc[["Collagen", "Fibroblast activation"], axes[1]].mean() < 0:
        L[axes[1]] *= -1
    return w[::-1], L


def project(z, L):
    x = z[common] @ L
    x[epi[0]] = -z["Keratin response"]
    x[epi[1]] = z.Barrier
    return x


def make():
    arms, info, allv = pd.read_pickle(Q / "paired.pkl")
    active = {k: v[2] for (k, arm), v in arms.items() if arm == "Active"}
    assert len(active) == 15 and sum(map(len, active.values())) == 411
    tags = ["Full", "Skin", "Joint", "Gut"] + list(active)
    variants = {}
    weights = []
    checks0 = []
    pc = []
    for excluded in tags:
        keep = {k: y for k, y in active.items() if scope(k) != excluded and k != excluded}
        w, L = fit(keep)
        variants[excluded] = L
        out = excluded if excluded not in active else "GSE" + excluded
        for j, key in enumerate(axes):
            for r in common:
                weights.append(
                    dict(
                        excluded=out,
                        studies=len(keep),
                        people=sum(map(len, keep.values())),
                        axis=key,
                        score=r,
                        weight=L.loc[r, key],
                        variance=w[j],
                    )
                )
            pc.append(
                dict(
                    excluded=out,
                    axis=key,
                    congruence=1 - cosine(L[key], variants["Full"][key]),
                    variance=w[j],
                )
            )
    # Infer number of prominent directions in the joint descriptive fit.
    rng = np.random.default_rng(20261222)
    a = np.stack(
        [z[common].std().to_numpy() ** 2 / np.trace(z[common].cov()) for z in active.values()]
    )
    n = 1500
    e = []
    for (k, z), var in zip(active.items(), a):
        null = rng.normal(size=(n, len(z) - 1, len(common)))
        null /= np.sqrt(np.sum(null * null, axis=1, keepdims=True))
        null *= np.sqrt(var)
        e.append(np.transpose(null, (0, 2, 1)) @ null)
    values = np.linalg.eigvalsh(np.mean(e, axis=0))[:, ::-1]
    comp = fit(active)[0]
    save(
        [
            dict(
                rank=j + 1,
                variance=w,
                nullmean=np.mean(values[:, j]),
                null95=np.quantile(values[:, j], 0.95),
                p=(1 + (values[:, j] >= w).sum()) / (n + 1),
            )
            for j, w in enumerate(comp)
        ],
        "dimensions",
    )
    save(pc, "similarity")
    save(weights, "loadings")
    endpoints = pd.read_pickle(W / "core25/private/endpoints.pkl")
    proj = {}
    traces = []
    tx = []
    co = []
    clin = []
    dis = []
    ext = []
    donor = []
    for (k, arm), (u, v, y, drug) in arms.items():
        org = scope(k)
        tag0 = tag(k)
        ax = axes + epi if org != "Joint" else axes
        a = project(u, variants[org])
        b = project(v, variants[org])
        x = b - a
        proj[k, arm] = (a, b, x)
        if arm == "Active":
            la = variants[org]
            zz = y[common].cov()
            for j, key in enumerate(axes):
                dis.append(
                    dict(
                        **tag0,
                        axis=key,
                        people=len(y),
                        heldout_variance=la[key] @ zz @ la[key] / np.trace(zz),
                        congruence=1 - cosine(la[key], variants["Full"][key]),
                    )
                )
            for key in ax:
                for marker in checks + (
                    ["Gland", "Keratin response", "Barrier"] if org != "Joint" else []
                ):
                    if marker not in y or (
                        marker in ["Keratin response", "Barrier"] and key in epi
                    ):
                        continue
                    if marker in ["Injury", "Enterocyte", "Gland"] and org != "Gut":
                        continue
                    if marker in ["Skin differentiation", "Basal"] and org != "Skin":
                        continue
                    if set(panels[marker]) & set(
                        sum(
                            [
                                panels[q]
                                for q in (
                                    common if key in axes else ["Keratin response", "Barrier"]
                                )
                            ],
                            [],
                        )
                    ):
                        continue
                    co.append(
                        dict(
                            **tag0,
                            axis=key,
                            marker=marker,
                            people=len(x),
                            **corr(x[key], y[marker]),
                        )
                    )
            for (s, ep), d in endpoints.items():
                if s != k:
                    continue
                family = (
                    "Tissue"
                    if ep in ("Microvillus length", "Synovial inflammation")
                    else "Clinical"
                )
                # match local changes in the exact score subset
                if k == "139179":
                    l, h = info[k, arm]
                    p0 = (h.severity - l.severity).dropna().index
                    l, h = [f.loc[p0, y.columns].groupby("who").mean() for f in [l, h]]
                    sub = project(h - l, variants[org])
                else:
                    sub = x
                q = sub.join((-d.endpoint).rename("improve"), how="inner")
                assert len(q) == len(d)
                for key in ax:
                    clin.append(
                        dict(
                            **tag0,
                            axis=key,
                            family=family,
                            outcome=ep,
                            people=len(q),
                            **corr(q[key].rank(), q.improve.rank()),
                        )
                    )
        for key in ax:
            traces.append(
                dict(
                    **tag0,
                    arm=arm,
                    axis=key,
                    people=len(x),
                    positive=int((x[key] > 0).sum()),
                    **summary(x[key]),
                )
            )
        if arm == "Placebo":
            act = project(active[k], variants[org])
            for name in ax:
                t = st.ttest_ind(act[name], x[name], equal_var=False)
                tx.append(
                    dict(
                        **tag0,
                        axis=name,
                        people=len(act) + len(x),
                        treated=len(act),
                        placebo=len(x),
                        beta=act[name].mean() - x[name].mean(),
                        lo=t.confidence_interval().low,
                        hi=t.confidence_interval().high,
                        p=t.pvalue,
                    )
                )
    pd.to_pickle((variants, proj), Q / "model.pkl")
    save(dis, "variance")
    c = save(co, "markers", "axis")
    t = save(traces, "changes", "arm")
    f = save(tx, "treatment")
    b = save(clin, "endpoints", "family")
    pooled = []
    for name, v, cols, test in [
        ("Change", t[t.arm == "Active"], ["axis"], summary),
        ("Trial", f, ["axis"], summary),
        ("Activity", b[b.family == "Clinical"], ["axis"], fisher),
        ("Independent RNA", c, ["axis", "marker"], fisher),
    ]:
        for keys, rows in v.groupby(cols):
            for block, w in [("All", rows), *rows.groupby("tissue")]:
                if len(w) < 3:
                    continue
                pooled.append(
                    dict(
                        family=name,
                        axis=keys[0],
                        measure=keys[1] if len(keys) > 1 else name,
                        region=block,
                        studies=len(w),
                        people=w.people.sum(),
                        positive=(w.beta > 0).sum(),
                        **test(w.beta),
                    )
                )
    u = save(pooled, "pooled", ["family", "region"])
    print(
        u.query('region=="All" and (family!="Independent RNA" or q<.05)')
        .round(3)
        .to_string(index=False)
    )
    print("heldout variance", pd.DataFrame(dis).groupby("axis").heldout_variance.mean().to_dict())


if __name__ == "__main__":
    make()
