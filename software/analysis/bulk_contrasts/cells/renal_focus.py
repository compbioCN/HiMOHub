from renal_design import *

"""Summarize cross-classified spatial results and decompose detection rates exactly."""


def decomposition():
    # x is per cell class, gene and patient sample, within location.
    # Equal donor weighting. Missing classes do not require imputed expression.
    rng = np.random.default_rng(20261218)
    rates = []
    parts = []
    gj = [genes.index(g) for g in REN]
    for run, m, dx, cond, ix, case in sets():
        if run != "batch0" or cond != "SLE":
            continue
        for h in [1, 2, 0]:
            C = n[m, ix, h, :-1]
            Y = x[m, ix, h, :-1, :][:, :, gj]
            ok = C.sum(1) >= 50
            g = case[ok]
            c = C[ok]
            y = Y[ok]
            assert min(Counter(g).values()) >= 3
            # Exact separation using equal weights per patient in each arm and arm-level weighted detection rate.
            dat = {}
            for k in [0, 1]:
                i = np.flatnonzero(g == k)
                idx = np.vstack([i[None, :], rng.choice(i, (2000, len(i)), replace=True)])
                pp = c[i] / c[i].sum(1)[:, None]
                yy = 100 * y[i] / c[i].sum(1)[:, None, None]
                # Resampling multipliers by source sample. Keep subtype identities and denominators linked.
                W = np.array([(idx == j).mean(1) for j in i]).T
                p = W @ pp
                z = np.einsum("ri,ijk->rjk", W, yy)
                assert np.allclose(p.sum(1), 1)
                dat[k] = (
                    p[..., None],
                    z,
                    np.divide(z, p[..., None], out=np.zeros_like(z), where=p[..., None] > 0),
                )
            a, u, b = dat[1]
            d, v, e = dat[0]
            both = a * d > 0
            composition = np.where(both, (a - d) * (b + e) / 2, 0)
            within = np.where(both, (b - e) * (a + d) / 2, 0)
            unresolved = np.where(both, 0, u - v)
            assert np.allclose(u - v, composition + within + unresolved, atol=1e-10)
            den1 = u.sum(1)
            den0 = v.sum(1)
            for j, gene in enumerate(REN):
                row = dict(
                    gene=gene,
                    region=regions[h],
                    n1=sum(g),
                    n0=len(g) - sum(g),
                    mean1=den1[0, j],
                    mean0=den0[0, j],
                )
                for label0, T in [
                    ("delta", (u - v)),
                    ("fraction_term", composition),
                    ("within_rate_term", within),
                    ("unresolved", unresolved),
                ]:
                    values = T[:, :, j].sum(1)
                    lo, hi = np.quantile(values[1:], [0.025, 0.975])
                    row.update({label0: values[0], label0 + "_lo": lo, label0 + "_hi": hi})
                rates.append(row)
                for ci, cell in enumerate(cells[:-1]):
                    parts.append(
                        dict(
                            gene=gene,
                            region=regions[h],
                            cell=cell,
                            n1_nonzero=sum(c[g == 1, ci] > 0),
                            n0_nonzero=sum(c[g == 0, ci] > 0),
                            fraction1=a[0, ci, 0],
                            fraction0=d[0, ci, 0],
                            rate1=b[0, ci, j] if a[0, ci, 0] else "",
                            rate0=e[0, ci, j] if d[0, ci, 0] else "",
                            fraction_term=composition[0, ci, j],
                            within_rate_term=within[0, ci, j],
                            unresolved=unresolved[0, ci, j],
                            detected1=u[0, ci, j],
                            detected0=v[0, ci, j],
                        )
                    )
    write("renal_decomposition.tsv", rates)
    write("renal_terms.tsv", parts)
    return rates


def fmt(a, keys, prefix):
    return {prefix + k: a.get(k, "") for k in keys.split()}


def summary():
    armids = ("batch0", "unambiguous", "prob80", "all_batches")
    designs = {(r["run"], r["case"], r["region"], r["cell"]): r for r in read("renal_design.tsv")}
    comp = {(r["run"], r["case"], r["region"], r["cell"]): r for r in read("renal_composition.tsv")}
    ev = {
        (r["run"], r["case"], r["region"], r["cell"], r["gene"]): r
        for r in read("renal_rna.tsv.gz")
        if r["gene"] in REN
    }
    rows = []
    models = []
    for cond, dx in disease.items():
        for region in ["glomerular", "periglomerular", "other", "glom_minus_peri"]:
            for cell in levels:
                key = (cond, region, cell)
                primary = ("batch0", *key)
                d = designs[primary]
                f = comp.get(primary, {})
                for gene in REN:
                    est = [ev.get((run, *key, gene), {}) for run in armids]
                    e = est[0]
                    valid = [v for v in est if v]
                    agree = int(
                        len(valid) == 4
                        and all(float(q["effect"]) * float(e["effect"]) > 0 for q in valid)
                    )
                    rep = int(agree and max(float(q["q"]) for q in valid) < 0.05)
                    row = dict(
                        project="GEO/GSE294965",
                        disease_id=dx,
                        case=cond,
                        gene=gene,
                        region=region,
                        cell=cell,
                        id=d["id"],
                        n1=d["n1"],
                        n0=d["n0"],
                        status="estimated"
                        if e
                        else "not_enough_units"
                        if not int(d["enough"])
                        else "expression_filter",
                        **fmt(e, "effect se lo hi p q q_model", ""),
                        **fmt(f, "n1 n0 effect lo hi p q", "fraction_"),
                        n_specs=len(valid),
                        all_same_sign=agree,
                        all_q05_same_sign=rep,
                    )
                    for t0, v in zip(armids[1:], est[1:]):
                        row.update(fmt(designs[(t0, *key)], "n1 n0", t0 + "_"))
                        row.update(fmt(v, "effect p q", t0 + "_"))
                    rows.append(row)
    write("renal_focus.tsv", rows)
    pooled = []
    units = {}
    seen = Counter()
    for r in rows:
        if r["case"] != "SLE" or r["region"] != "glomerular":
            continue
        if r["q"] and float(r["q"]) < 0.05:
            seen[r["cell"]] += 1
        if r["cell"] == "MAC_and_Mono":
            pooled.append(r)
    print("LN Glom BH hits, all views share data:", seen)
    for q in pooled:
        print(q["gene"], q["effect"], q["q"], q["all_same_sign"], q["all_q05_same_sign"])
    print(
        "LN Glom minus periglomerular",
        [
            (v["gene"], v["cell"], round(float(v["effect"]), 2), v["all_q05_same_sign"])
            for v in rows
            if v["case"] == "SLE"
            and v["region"] == "glom_minus_peri"
            and v["q"]
            and float(v["q"]) < 0.05
        ],
    )


def go():
    summary()
    for r in decomposition():
        if r["region"] == "Glomerular":
            print(
                r["gene"],
                *[
                    round(r[k], 4)
                    for k in ("delta", "fraction_term", "within_rate_term", "unresolved")
                ],
            )


if __name__ == "__main__":
    go()
