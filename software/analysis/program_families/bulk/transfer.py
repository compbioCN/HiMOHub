"""Re-evaluate frozen bulk modules after structured or exhaustive single-gene omissions."""

import os, sys
import numpy as np, pandas as pd
from pathlib import Path
import scipy.stats as st
from scipy.stats import false_discovery_control as bh

H = Path(__file__).resolve().parent
O = H.parents[1] / "program_discovery/evaluation"
D = H / "data"
D.mkdir(exist_ok=True)


def read(n):
    return pd.read_table(O / (n + ".tsv"), dtype={"idx": str, "disease_id": str})


def save(t, f):
    t.to_csv(D / (f + ".tsv"), sep="\t", index=False)


def run():
    sys.path.insert(0, str(O))
    import modules as m

    t = read("bulk/tests")
    weights = {k: v.sort_values("rank") for k, v in read("bulk/weights").groupby("module")}
    e = read("bulk/effects")
    rows = []
    alljack = []
    for idx, v in e.groupby("idx"):
        gs, meta, Z, X, *_ = m.load(idx)
        Q, B = np.linalg.qr(X)
        A = np.linalg.solve(B, Q.T)
        h = 1 - (Q**2).sum(1)
        pair = m.C[idx].covariates == "pair"
        for r in v.itertuples():
            u = weights[r.module]
            u = u[u.gene.isin(gs)]
            y = Z[:, gs.get_indexer(u.gene)] * u.weight.values[None, :]
            n = len(u)
            assert n == r.n_measured
            total = y.sum(1)[:, None]
            scenarios = ["Full", "Top1", "Top5", "Top10", "Half", "Odd", "Even"]
            a = np.column_stack(
                [
                    total,
                    y[:, 1:].sum(1),
                    y[:, 5:].sum(1),
                    y[:, 10:].sum(1),
                    y[:, n // 2 :].sum(1),
                    y[:, ::2].sum(1),
                    y[:, 1::2].sum(1),
                    total - y,
                ]
            )
            a /= a.std(0, ddof=1)
            if pair:
                j = len(a) // 2
                w = a[:j] - a[j:]
                df = j - 1
                b = w.mean(0)
                se = w.std(0, ddof=1) / np.sqrt(j)
            else:
                beta = A @ a
                df = len(a) - X.shape[1]
                b = beta[1]
                se = np.linalg.norm((a - X @ beta) * (A[1] / h)[:, None], axis=0)
            assert np.allclose(b[:2], [r.effect, r.top_removed], rtol=0, atol=1e-7)
            pp = 2 * st.t.sf(abs(b / se), df)
            assert abs(pp[0] - r.p) < 1e-7
            fields = [
                idx,
                r.module,
                r.context,
                r.project,
                r.block,
                r.split,
                r.assay,
                r.top_gene,
                len(a),
                n,
            ]
            for j, key in enumerate(scenarios):
                rows.append(fields + [key, b[j], se[j], pp[j]])
            for g, x, z, p in zip(u.gene, b[7:], se[7:], pp[7:]):
                alljack.append(fields + [g, x, z, p])
    cols = "idx module context project block split assay top_gene units measured".split()
    d = pd.DataFrame(rows, columns=cols + ["scenario", "effect", "se", "p"])
    q = pd.DataFrame(alljack, columns=cols + ["omitted", "effect", "se", "p"])
    save(q, "jackknife")
    save(d, "effects")
    t = t.set_index("module")
    rows = []
    for (mod, scenario), g in d.groupby(["module", "scenario"]):
        train = g[g.split == "discovery"].iloc[0]
        sgn = np.sign(t.loc[mod, "train_effect"])
        z = g[g.split != "discovery"]
        assert z.block.nunique() == len(z)
        for scope in ["all", "cross", "within"]:
            v = z if scope == "all" else z[z.split == scope]
            aligned = v.effect * sgn
            n = len(v)
            one = np.sort(np.where(aligned > 0, v.p / 2, 1 - v.p / 2))
            p2 = min(1, (n - 1) * one[1]) if n >= 2 else 1
            p1 = min(1, n * one[0]) if n >= 1 else 1
            rows.append(
                [
                    mod,
                    train.context,
                    train.top_gene,
                    scenario,
                    scope,
                    sgn,
                    train.effect,
                    n,
                    (aligned > 0).sum(),
                    p1,
                    p2,
                ]
            )
    u = pd.DataFrame(
        rows, columns="module context top_gene scenario scope sign discovery n agree p1 p2".split()
    )
    for j in ["1", "2"]:
        u["q" + j] = u.groupby(["scenario", "scope"])["p" + j].transform(bh)
    assert np.allclose(
        u.query("scenario=='Full' and scope=='all'").set_index("module").loc[t.index].q2, t.q_two
    )
    save(u, "replication")
    tab = (
        u.assign(hit=u.q2 < 0.05, pass1=u.q1 < 0.05)
        .groupby(["scope", "scenario"])
        .agg(n=("n", "sum"), agree=("agree", "sum"), one=("pass1", "sum"), two=("hit", "sum"))
        .reset_index()
    )
    save(tab, "summary")
    print(tab.to_string(index=False))
    v = u[u.scope == "all"].pivot(index="module", columns="scenario", values="q2")
    print("Retained:", (v[v.Full < 0.05] < 0.05).sum())
    print("Every ablation:", v.max(axis=1).lt(0.05).sum())
    a = q[q.split != "discovery"].merge(
        d[d.scenario == "Full"][["idx", "module", "effect"]].rename(columns={"effect": "full"}),
        on=["idx", "module"],
    )
    z = (
        a.assign(reversed=a.effect * a.full < 0, change=abs(a.effect - a.full))
        .groupby(["idx", "module", "split", "context", "top_gene", "full"])
        .agg(
            change=("change", "max"),
            flips=("reversed", "sum"),
            min_beta=("effect", "min"),
            max_beta=("effect", "max"),
        )
        .reset_index()
    )
    save(z, "influence")
    print(
        z.assign(flip=z.flips > 0, mid=abs(z.full) < 0.2)
        .groupby(["split", "mid"])
        .flip.agg(["size", "sum"])
    )


if __name__ == "__main__":
    run()
