"""Recheck primary endpoints without fitting or reusing the first AUROC code."""

from read import *
from scipy.stats import false_discovery_control, norm
import zipfile


def tab(k):
    return pd.read_table(O / f"Clinical28_{k}.tsv", keep_default_na=False)


def run():
    t, x, m, y, u = pd.read_pickle(P / "inputs.pkl")
    score, A, B = pd.read_pickle(P / "models.pkl")["Full"]
    assert len(t) == 275 and t.pid.nunique() == 190 and t.proc.eq("biopsy").all()
    assert m.index.is_unique and m.pid.nunique() == 919 and m.nancy.count() == 1183
    inc = m.groupby("pid").nancy.transform("count") > 0
    assert len(m[~inc]) == 731 and m[~inc].pid.nunique() == 376 and m.loc[inc].pid.nunique() == 543
    assert len(set(m.loc[~inc, "pid"]) & set(score.pid)) == 0
    assert m[inc].index.equals(score.index)
    np.testing.assert_allclose(B.loc[~inc].mean(), 0, atol=1.0e-9)
    np.testing.assert_allclose(B.loc[~inc].std(ddof=0), 1, atol=1.0e-9)
    assert set(t.index) == set(A.index)
    p, pa = pd.read_pickle(P / "patients.pkl")[0]
    e = score.dropna(subset=["nancy"])
    assert (
        e.groupby("pid").size().sum() == 1183
        and p.remission.sum() == 147
        and p[p.remission].active.sum() == 40
    )
    assert p["Blood"].notna().sum() == 472 and p.loc[p.remission, "Blood"].notna().sum() == 131
    assert (e[e.endoremiss.eq(1)].typere == "I").sum() > 0
    u0 = score[score.typere.eq("I")].pid.unique()
    r = p.loc[p.remission & ~p.index.isin(u0)]
    assert len(r) == 106 and r.active.sum() == 25 and r.dropna(subset=["Blood"]).active.sum() == 21
    g = tab("gain")
    for _, j in g.groupby(["version", "group"]):
        np.testing.assert_allclose(j.q, false_discovery_control(j.p), rtol=1e-8)
    for _, r in g.query("version=='Full' and group in ['Primary','Blood']").iterrows():
        a = p[p.remission] if r.scope == "Remission" else p
        h = a[["active", r.model, r.comparator]].dropna()
        assert r.people == len(h) and r.active == h.active.sum()
        z = h[[r.model, r.comparator]].to_numpy()
        z1 = z[h.active.to_numpy()]
        z0 = z[~h.active.to_numpy()]
        ub = []
        for k in [0, 1]:
            part = []
            for w, q in [(z1[:, k], z0[:, k]), (-z0[:, k], -z1[:, k])]:
                v = np.sort(q)
                part.append(
                    (np.searchsorted(v, w, "left") + np.searchsorted(v, w, "right")) / 2 / len(v)
                )
            ub.append(part)
        diffs = [i - j for i, j in zip(*ub)]
        mu = diffs[0].mean()
        se = np.sqrt(sum(a.var(ddof=1) / len(a) for a in diffs))
        np.testing.assert_allclose(
            [r.gain, r.lo, r.hi, r.p],
            [
                mu,
                mu - 1.959963984540054 * se,
                mu + 1.959963984540054 * se,
                2 * norm.sf(abs(mu / se)),
            ],
            rtol=1e-8,
        )
    print(
        "Verified participants, annotation units, model references, primary contrasts and paired covariance."
    )
    for f in O.glob("*.tsv"):
        x = pd.read_table(f, keep_default_na=False)
        assert not set(x.columns).intersection(["pid", "who", "sample", "sample_id", "gsm"])
        assert len(x) > 0 and np.isfinite(x.select_dtypes("number")).all().all()
    assert len(list(O.glob("*.tsv"))) == 20
    print("Verified 20 aggregate tables.")


def package():
    with zipfile.ZipFile(
        D / "MSCCR_replay.zip", "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as z:
        for name in [
            "README.md",
            "Legend.md",
            "Results.md",
            "Methods.md",
            "replay.py",
            "design.md",
            "design.sha256",
            "public/Clinical28_reference.tsv",
            "public/Clinical28_weights.tsv",
            "public/Clinical28_sources.tsv",
            "public/Clinical28_auc.tsv",
            "public/Clinical28_gain.tsv",
            "public/Clinical28_sampling.tsv",
            "public/Clinical28_budget.tsv",
        ]:
            z.write(D / name, "MSCCR_replay/" + name)


if __name__ == "__main__":
    run()
    package()
