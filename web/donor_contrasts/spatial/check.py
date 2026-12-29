"""Inspect two-gene contribution, leave-one-gene sensitivity and untransformed count allocation."""

import numpy as np
import pandas as pd
from scipy import stats


def sensitivity(field, G, U, idx, design, v, Y, gene, W, z, residual, E, F):
    assert Y.ndim == 1
    n = len(v)
    w = np.array([[t.get(g, 0) for t in W.values()] for g in gene])
    w = w / w.sum(axis=0)

    def cor(X, y):
        r = z(X).T @ z(y) / n
        r[X.std(0) < 1.0e-12] = np.nan
        return r

    rawR = cor(G, Y)
    main = G @ w
    r = cor(main, Y)
    other = cor(residual(np.log1p(U), design) @ w, Y)
    # Exclude single transcripts, allowing effects from either member gene.
    left = cor(main[:, idx] - G * w[np.arange(len(gene)), idx], Y)
    SminusI = np.where(idx == 0, r[1] - left, left - r[0])
    # Secondary contrast of the pair with the remaining genes.
    WP = w[:, 2:].copy()
    h = np.flatnonzero(WP.sum(1))
    ix = np.argmax(WP[h], axis=1)
    m = G @ WP
    left2 = cor(m[:, ix] - G[:, h] * WP[h, ix], Y)
    diff = np.where(ix == 0, left2 - r[3], r[2] - left2)
    out = {("gene", g): x for g, x in zip(gene, rawR)}
    out.update({(E, g): x for g, x in zip(gene, SminusI)})
    out.update({(F, gene[i]): x for i, x in zip(h, diff)})
    out.update({(E, "raw log1p"): other[1] - other[0], (F, "raw log1p"): other[2] - other[3]})
    return [(*field, t, g, x) for (t, g), x in out.items()]


def counts(field, P, U, genes, remainder):
    # Gate on opposite halves of the two individual channel distributions.
    hi = P > np.median(P, axis=0)
    lo = P < np.median(P, axis=0)
    rows = []
    for gate, k in [
        ("CD45 high PanCK low", hi[:, 0] & lo[:, 1]),
        ("PanCK high CD45 low", hi[:, 1] & lo[:, 0]),
    ]:
        vals = U[k].sum(0)
        rows.append(
            (
                *field,
                gate,
                k.sum(),
                vals[genes.index("S100A8")],
                vals[genes.index("S100A9")],
                sum(vals[i] for i, g in enumerate(genes) if g in remainder),
            )
        )
    return rows


def summarize(raw, tab, save, infer):
    group = ["project", "id", "record", "group_code"]
    rs = pd.DataFrame(raw, columns=group + ["metric", "test", "value"])
    factor = ["project", "metric", "test"]
    u = rs.groupby(factor + ["record", "group_code"], as_index=False).agg(
        value=("value", "mean"), fields=("value", "count")
    )
    u = u.groupby(factor + ["record"], as_index=False).agg(
        value=("value", "mean"), fields=("fields", "sum")
    )
    save(u, "sensitivity_units")
    save(
        u.groupby(factor, as_index=False).agg(
            units=("value", "count"),
            n_fields=("fields", "sum"),
            effect=("value", "mean"),
            positive=("value", lambda x: (x > 0).sum()),
        ),
        "sensitivity",
    )
    allocation(tab, save, infer)


def allocation(tab, save, infer, prefix=""):
    group = ["project", "id", "record", "group_code"]
    t = pd.DataFrame(tab, columns=group + ["gate", "cells", "S100A8", "S100A9", "other"])
    t["pair"] = t.S100A8 + t.S100A9
    save(t, prefix + "gated_counts")
    gate = t.set_index(group + ["gate"]).unstack()
    h = "CD45 high PanCK low"
    l = "PanCK high CD45 low"
    out = []
    for gene in ["S100A8", "S100A9", "pair"]:
        x, y, b, d = [gate[(g, k)] for g, k in [(gene, l), (gene, h), ("other", l), ("other", h)]]
        denom = x + y + b + d
        # Per field stratified odds aggregates over independently defined specimens.
        g = (
            pd.DataFrame(dict(num=x * d / denom, den=y * b / denom))
            .fillna(0)
            .groupby(["project", "record", "group_code"])
            .sum()
            .reset_index()
        )
        g["test"] = gene
        g["log2odds"] = np.log2(g.num / g.den)
        out.append(g)
    sp = pd.concat(out, ignore_index=True)
    save(sp, prefix + "allocation_specimens")
    assert np.isfinite(sp.log2odds).all()
    ut = sp.groupby(["project", "test", "record"], as_index=False).log2odds.mean()
    tab = (
        ut.groupby(["project", "test"])
        .log2odds.apply(lambda x: infer(x.to_numpy()))
        .unstack()
        .reset_index()
    )
    tab["q"] = stats.false_discovery_control(tab.p)
    tab["odds_ratio"] = 2**tab.effect
    tab["odds_ratio_lo"] = 2**tab.lo
    tab["odds_ratio_hi"] = 2**tab.hi
    save(tab, prefix + "allocation")
