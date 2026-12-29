"""Recompute headline statistics from matched donor arrays and check PDFs."""

from base import *
from qa_pdf import audit
from itertools import combinations
from statsmodels.stats.multitest import multipletests


def eq(a, b):
    np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-7)


def verify():
    for f in O.glob("*.tsv"):
        d = pd.read_table(f)
        assert len(d) > 0 and set(d.columns).isdisjoint(
            {"patient", "participant", "donor", "pid", "unit", "uid", "sample"}
        )
        if "q" in d:
            for _, a in d.groupby("fold") if f.stem.endswith("_triplet") else [(None, d)]:
                eq(multipletests(a.p, method="fdr_bh")[1], a.q)
        if "q_delta" in d:
            eq(multipletests(d.p_delta, method="fdr_bh")[1], d.q_delta)
    r = out("shares")
    s = out("triplet")
    assert (r.MonoMac_difference > 0).all()
    assert r.query("analysis=='Full'").profiles.sum() == 3203123
    assert not r.duplicated(["analysis", "block"]).any()
    for _, z in r.iterrows():
        for k in G:
            eq(z[k + "_T"] + z[k + "_MonoMac"] + z[k + "_partner"], 1)
    for (k, m), h in r.groupby(["fold", "analysis"]):
        gt = s[(s.fold == k) & (s.analysis == m) & s.contrast.eq("MonoMac_difference")].iloc[0]
        eq(st.ttest_rel(h.S100_MonoMac, h.IFN_MonoMac).confidence_interval(), [gt.lo, gt.hi])
    for name, d in pd.read_pickle(P / "region.pkl"):
        # Partial out anatomical labels with subject-visit indicators by direct weighted least squares.
        f = d[["visit_key", "site"]].astype(str)
        m = pd.get_dummies(f, dtype=float)
        X = np.c_[d[["IFN", "S100"]], m]
        w = np.sqrt(
            1
            / d.groupby("visit_key").site.transform("size")
            / d.pid.map(d[["pid", "visit_key"]].drop_duplicates().groupby("pid").size())
        ).values
        beta = np.linalg.lstsq(w[:, None] * X, w * d.injury.values, rcond=None)[0][:2]
        g = out("injury").query(
            "study==@name and test=='Joint injury on scores' and dx=='Both' and mask=='Full'"
        )
        eq(beta, g.estimate)
        x = pd.get_dummies(d[["site", "dx"]], dtype=float).to_numpy()
        y = d[["IFN", "S100"]].to_numpy()
        z = y - x @ np.linalg.lstsq(w[:, None] * x, w[:, None] * y, rcond=None)[0]
        mean = np.average(z * z, weights=w * w, axis=0)
        corr = []
        for _, a in d.reset_index(drop=True).groupby("pid"):
            v = []
            for _, b in a.groupby("visit_key"):
                v.append(np.mean([z[i] * z[j] for i, j in combinations(b.index, 2)], axis=0))
            corr.append(np.mean(v, axis=0))
        g = out("regional").query("study==@name and mask=='Full'")
        eq(np.mean(corr, axis=0) / mean, g.estimate.iloc[:2])
    for tag, a, b in pd.read_pickle(P / "paired.pkl"):
        d = out("paired").query("context==@tag")
        for k in G:
            eq(st.spearmanr(a[k], b[k]).statistic, d[d.program == k].estimate.iloc[0])
    for name, n in [("S91", 6), ("S92", 8)]:
        errors, docs, images = audit(name, W / "output")
        assert not errors and not images and len(docs) == n + 1
    print(
        "PASS | BH, triplet contrasts, fixed-effect joint slopes, regional concordance, blood correlation, vector PDFs"
    )


if __name__ == "__main__":
    verify()
