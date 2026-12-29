from common import *
from scipy.stats import rankdata

cols = ["Defense", "Gland", "Other defense"]
partners = {
    "Adhesion": M["Adhesion"],
    "Endothelium": M["Endothelium"],
    "CA4": "CA4",
    "IL1B": "IL1B",
    "IgG": "IGHG1",
    "Plasma": M["Plasma"],
    "WNT2B": "WNT2B",
    "HLA-DRA": "HLA-DRA",
    "T cells": M["T cells"],
    "Myeloid": M["Myeloid"],
    "Fibroblast": M["Fibroblast"],
    "Activated stroma": M["Activated stroma"],
}


def get():
    d = pd.read_pickle(W / "history25/private/joint.pkl")[0]
    b = pd.read_pickle(W / "core26/private/bowel.pkl")
    x = d[(d.study != "GSE282122") & d.visit.isin(["Baseline", "Index"])].copy()
    y = x[["pid", "site", "visit"]].copy()
    for name, genes in ({k: E[k] for k in cols} | partners).items():
        y[name] = panel(x, genes)
    k = ["pid", "site"]
    v = b[b.study != "GSE282122"].set_index(k)
    t = []
    for ep in ["Follow-up", "Change"]:
        p = y[y.visit == "Index"].drop(columns="visit").set_index(k)
        if ep == "Change":
            p = p - y[y.visit == "Baseline"].drop(columns="visit").set_index(k)
        assert p.index.is_unique
        j = pd.concat([v[["history", "study"]], p.loc[v.index]], axis=1).reset_index()
        j["visit"] = ep
        assert j.notna().all().all()
        t.append(j)
    return pd.concat(t)


def support():
    rng = np.random.default_rng(8810)
    reps = 20000
    x = get()
    src = []
    store = []
    for (state, visit), v in x.groupby(["history", "visit"]):
        if state == "New activity":
            continue
        h = v.groupby(["study", "pid"])[cols + list(partners)].mean().reset_index()
        ids = h.groupby("study").size()
        h = h[h.study.isin(ids.index[ids >= 5])].copy()
        for label, frames in [
            ("Pooled", list(h.groupby("study"))),
            *[(k, [(k, z)]) for k, z in h.groupby("study")],
        ]:
            if label == "Pooled" and len(frames) < 2:
                continue
            obs = []
            null = 0
            n = 0
            sites = 0
            for k, a in frames:
                nr = len(a)
                sites += int((v.study == k).sum())
                s = rankdata(a[cols + list(partners)].to_numpy(), axis=0)
                r = (s - s.mean(0)) / s.std(0)
                X = r[:, :3]
                Y = r[:, 3:]
                b = X.T @ Y
                obs.append(b)
                B = rng.permuted(np.tile(np.arange(nr), (reps, 1)), axis=1)
                null += np.matmul(X[B].transpose(0, 2, 1), Y)
                n += nr
            mat = np.sum(obs, axis=0)
            p = (1 + (np.abs(null) >= np.abs(mat) - 1e-9).sum(0)) / (reps + 1)
            for i, name in enumerate(cols):
                for j, partner in enumerate(partners):
                    src.append(
                        dict(
                            study=label,
                            studies=len(frames),
                            state=state,
                            visit=visit,
                            center=name,
                            partner=partner,
                            people=n,
                            sites=sites,
                            rho=mat[i, j] / n,
                            p=p[i, j],
                        )
                    )
            store.append(((label, state, visit), obs, n))
    pd.to_pickle((x, store), Q / "validation.pkl")
    y = write(src, "validation", ["study", "state", "visit", "center"])
    print(
        y.query('state=="Resolved" and study=="Pooled" and visit=="Change"')
        .sort_values("p")
        .head(23)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    support()
