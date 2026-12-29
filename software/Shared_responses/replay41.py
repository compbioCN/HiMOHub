"""Recompute key study-level tests from the aggregate tables. No network access."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

D = Path(__file__).resolve().parent / "shared_response_figures"
bh = stats.false_discovery_control
pair = ["first", "second"]


def read(name):
    return pd.read_table(D / (name + ".tsv"))


def core(name):
    return read("core/public/" + name)


def check(x, y):
    np.testing.assert_allclose(x, y, atol=1e-8, rtol=2e-6)


def atlas():
    a = core("atlas85")
    assert a.signature.is_unique
    counts = [len(a)] + [(a[k] < .05).sum() for k in
                         ["tissue_q", "coord_q", "spatial_q2", "gut_blood_joint_q"]]
    assert counts == [85, 11, 15, 7, 5]
    print("Programs catalogued, recurrent in tissue, coordinated, spatially recurrent and meeting all gut–blood criteria:", *counts)


def contrasts():
    a = core("contrast_sources")
    assert not a.duplicated(["block"] + pair).any()
    # Every program pair has equal weight within a source. Sources have equal
    # weight within a split, irrespective of the number of pairs or donors.
    u = a.groupby(["split", "block", "tissue"]).agg(intensity=("intensity", "mean"),
            bias=("bias", "mean"), pairs=("first", "size")).reset_index()
    assert u.block.is_unique
    u["delta"] = u.intensity - u.bias
    u["blood"] = u.tissue.isin(["blood", "PBMC", "white blood cells"])
    rows = []
    for split, t in u.groupby("split"):
        for group, d in [("All", t), ("Half panels", t[t.pairs >= 27]),
                         ("Blood", t[t.blood]), ("Other", t[~t.blood])]:
            if len(d) < 4:
                continue
            test = stats.ttest_1samp(d.delta, 0)
            rows.append([split, group, len(d), d.intensity.mean(), d.bias.mean(),
                         d.delta.mean(), *test.confidence_interval(), test.pvalue])
    w = pd.DataFrame(rows, columns="split group sources intensity bias delta low high p".split())
    w["q"] = bh(w.p)
    keys = ["split", "group"]
    check(w.set_index(keys).sort_index(), core("overall").set_index(keys).sort_index()[w.columns[2:]])
    r = w.set_index(keys).loc[("Held out", "All")]
    print(f"Held-out sources (n = {r.sources:.0f}). Intensity {r.intensity:.6f}, bias {r.bias:.6f}, "
          f"difference {r.delta:.6f} (95% CI {r.low:.6f} to {r.high:.6f}), adjusted P = {r.q:.8f}")
    # A nonpositive mean in either split, or an unavailable pair, gives P = 1.
    ref = core("paired_replication")
    genes = core("contrast_genes")
    assert len(genes) == 55 and genes.eligible.sum() == 54
    for metric, n in [("intensity", 42), ("bias", 4)]:
        p = {}
        for key, d in a.groupby(pair):
            splits = [g[metric] for _, g in d.groupby("split")]
            assert len(splits) == 2 and min(map(len, splits)) >= 4
            p[key] = max(stats.ttest_1samp(x, 0).pvalue if x.mean() > 0 else 1. for x in splits)
        stored = ref[ref.metric == metric].set_index(pair)
        assert set(p) == set(genes[genes.eligible].set_index(pair).index)
        q = bh([p.get(key, 1.) for key in stored.index])
        check(q, stored.q_joint)
        assert (q < .05).sum() == n
        print(f"Replicating {metric} pairs: {n}/55, with 54 measurable")


def reversal():
    s = read("origin/source_scores").query("status == 'Combined'")
    keys = ["left", "right", "program"]
    assert not s.duplicated(keys + ["area", "source"]).any()
    x = s.groupby(keys + ["area"])["diff"].agg(["size", "mean", "std"])
    x = x[(x["size"] >= 8) & (x["std"] > 0)]
    x["p"] = 2 * stats.t.sf(abs(x["mean"]) * np.sqrt(x["size"]) / x["std"], x["size"] - 1)
    a = x.unstack("area").dropna()
    p = a.p.max(axis=1).where(a["mean"].prod(axis=1) < 0, 1)
    q = bh(p)
    ref = read("origin/reversal").query("eligible").set_index(keys)
    assert len(a) == len(ref) == 1187 and (q < .05).sum() == 19
    check(q, ref.loc[a.index, "q_rev"])
    n = a[q < .05].index.get_level_values("program").nunique()
    assert n == 15
    print(f"Reversals of lineage order: {(q < .05).sum()}/{len(a)}, across {n} programs")


def spatial():
    t = read("spatial/Tissue").query("model == 'Adjusted'")
    ref = read("spatial/Replication").query("model == 'Adjusted'")
    for kind, n in [("Within", 7), ("Between", 0)]:
        g = t[t.kind == kind].copy()
        g["positive"] = np.where(g["mean"] > 0, g.p / 2, 1 - g.p / 2)
        # Second smallest one-sided P for each sign. Adjust for five tissues,
        # testing recurrence in at least two, and for two directions.
        p = {}
        for key, d in g.groupby(["a", "b"]):
            assert d.tissue.nunique() == len(d) == 5
            pos = sorted(d.positive.fillna(1))[1]
            neg = sorted((1 - d.positive).fillna(1))[1]
            p[key] = min(1., 2 * 4 * min(pos, neg))
        stored = ref[ref.kind == kind].set_index(["a", "b"])
        assert set(p) == set(stored.index)
        q = bh([p[key] for key in stored.index])
        check(q, stored.q2)
        assert (q < .05).sum() == n
        label = "Same-program panels" if kind == "Within" else "Distinct-program pairs"
        print(f"{label} recurrent in at least two tissues: {n}/{len(q)}")


def injury():
    d = core("local_magnitude")
    assert d.groupby(pair).study.nunique().eq(2).all() and len(d) == 8
    d["joint"] = d[["minus_p", "plus_p"]].max(axis=1).where((d.minus > 0) & (d.plus > 0), 1.)
    q = bh(d.groupby(pair).joint.max())
    check(q, d.groupby(pair).both_q.first())
    assert (q < .05).sum() == 4
    print(f"Regional injury supported in both cohorts for both contrasts: 4/4, largest adjusted P = {max(q):.6f}")


def gut_blood():
    d = read("blood/public/conjunction")
    cols = [k[:-5] for k in d if k.endswith("_beta")]
    assert len(cols) == 7 and len(d) == 85
    p = d[[k + "_p" for k in cols]]
    ok = p.notna().all(axis=1) & (d[[k + "_beta" for k in cols]] > 0).all(axis=1)
    q = bh(p.max(axis=1).where(ok, 1))
    check(q, d.q_conjunction)
    assert (q < .05).sum() == 5
    print("Seven gut–blood conditions:", ", ".join(d.loc[q < .05, "program_name"]))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions by running Python without -O.")
    for fn in (atlas, contrasts, reversal, spatial, injury, gut_blood):
        fn()
    print("All aggregate checks passed.")
