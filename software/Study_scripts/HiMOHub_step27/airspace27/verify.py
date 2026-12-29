"""Verify S78 public results independently against the analysis inputs."""

from common import *


def near(x, y):
    np.testing.assert_allclose(x, y, rtol=2e-7, atol=1e-8)


def check():
    frames = {p.stem.split("_", 1)[1]: pd.read_table(p) for p in O.glob("Space27_*.tsv")}
    print({k: len(f) for k, f in frames.items()})
    assert len(frames) == 8 and sum(map(len, frames.values())) == 5743
    for key, f in frames.items():
        assert not f.isna().any().any(), key
        if "q" in f:
            assert ((0 <= f.p) & (f.p <= f.q) & (f.q <= 1)).all()
    m, a, b, pl = pd.read_pickle(Q / "cells.pkl")
    for (state, visit, outcome, partner), z in pl:
        h = frames["cells"]
        row = h[
            (h.state == state) & (h.visit == visit) & (h.center == outcome) & (h.partner == partner)
        ].iloc[0]
        assert row.people == len(z)
        near(row.rho, z[outcome].corr(z[partner], method="spearman"))
    z = frames["contrast"].query('study=="GSE100833 and GSE112366"')
    k = (
        frames["validation"]
        .query('study=="Pooled" and state=="Resolved"')
        .set_index(["visit", "center", "partner"])
    )
    for r in z.itertuples():
        left = k.loc[(r.visit, r.first, r.partner)].rho
        right = k.loc[(r.visit, r.second, r.partner)].rho
        near([r.rhoFirst, r.rhoSecond, r.beta], [left, right, left - right])
    src = pd.read_pickle(W / "history25/private/joint.pkl")[0]
    loc = (
        pd.read_pickle(W / "core26/private/bowel.pkl")
        .query("study in ['GSE100833','GSE112366'] and history=='Resolved'")
        .set_index(["study", "pid", "site"])
    )
    assert loc.index.is_unique and len(loc) == 44
    medians = {}
    for ep in ["Index", "Baseline"]:
        work = src[src.visit == ep].set_index(["study", "pid", "site"]).loc[loc.index]
        medians[ep] = pd.DataFrame(
            {
                p: work[gs.split()].mean(axis=1)
                for p, gs in [
                    ("Adhesion", M["Adhesion"]),
                    ("Defense", E["Defense"]),
                    ("IL1B", "IL1B"),
                    ("Gland", E["Gland"]),
                ]
            }
        )
    diff = (medians["Index"] - medians["Baseline"]).groupby(["study", "pid"]).mean()
    assert len(diff) == 35
    for y in ["Adhesion", "IL1B"]:
        for v in ["Defense", "Gland"]:
            r = sum(
                h[y].corr(h[v], method="spearman") * len(h) for _, h in diff.groupby(level="study")
            ) / len(diff)
            near(k.loc[("Change", v, y)].rho, r)
    raw = pd.read_pickle(Q / "skin_raw.pkl").query(
        'center=="Defense" and partner=="Interferon" and model=="Basic"'
    )
    w = raw.groupby(["study", "donor", "group"]).Outer.mean().unstack()
    assert len(w) == 21
    d = w.lesion - w.reference
    h = (
        frames["skin"]
        .query(
            "study=='All' and center=='Defense' and partner=='Interferon' and band=='Outer' and model=='Basic' and group=='paired'"
        )
        .iloc[0]
    )
    near([h.beta, h.p], [d.mean(), stats.ttest_rel(w.lesion, w.reference).pvalue])
    assert frames["colon"].q.min() > 0.05
    print("All S78 checks passed.")


if __name__ == "__main__":
    check()
