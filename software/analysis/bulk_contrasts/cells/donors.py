"""Donor-level checks of candidate genes and fixed, identical program membership."""

from cc import *
from genome import summary_stats, correct, design_keys
from scipy.sparse import load_npz


def matrix(obs, adj):
    cols = [np.ones(len(obs)), np.array([x["arm"] == "case" for x in obs], float)]
    if adj != "none":
        for k in adj.split("+"):
            v = np.array([r[k] for r in obs])
            assert "" not in v
            if len(np.unique(v)) < 2:
                continue
            if k == "age":
                cols.append(v.astype(float) - v.astype(float).mean())
            else:
                cols.extend((v == j).astype(float) for j in sorted(set(v))[1:])
    return np.column_stack(cols)


def fit(table, x):
    n, k = x.shape
    df = n - k
    if np.linalg.matrix_rank(x) != k or df < 3:
        return {}
    h = np.linalg.pinv(x)
    lev = (x * h.T).sum(1)
    if lev.max() > 0.99999:
        return {}
    z = np.column_stack(list(table.values()))
    coef = h @ z
    res = (z - x @ coef) / (1 - lev[:, None])
    b = coef[1]
    se = np.sqrt((h[1] ** 2) @ (res**2))
    delta = t.ppf(0.975, df) * se
    ok = se > 1e-10
    p = np.ones_like(se)
    p[ok] = 2 * t.sf(abs(b[ok] / se[ok]), df)
    loo = b[None, :] - h[1, :, None] * res
    np.testing.assert_allclose(loo[0], (np.linalg.pinv(x[1:]) @ z[1:])[1], atol=1e-9)
    return {
        f: dict(
            effect=b[i],
            se=se[i],
            lo=b[i] - delta[i],
            hi=b[i] + delta[i],
            p=p[i],
            loo_low=loo[:, i].min(),
            loo_high=loo[:, i].max(),
            loo_donor=int((b[i] * loo[:, i] > 0).all()),
        )
        for i, f in enumerate(table)
        if ok[i]
    }


def smallget(y, k):
    return y.get(k, "")


def summarize(est, lin, feature, kind):
    rs = [r for r in est if r["p"] != ""]
    if len(rs) < 2:
        return None
    y, v, p = [np.array([r[k] for r in rs])[:, None] for k in ["effect", "se", "p"]]
    terms = summary_stats(rs, y, v, p)
    out = dict(
        kind=kind,
        feature=feature,
        lineage=lin,
        **design_keys(rs),
        **{k: v[0] if isinstance(v, np.ndarray) else v for k, v in terms.items()},
    )
    adj = [r for r in rs if r["conditional_p"] != ""]
    if len(adj) >= 2:
        y, v, p = [
            np.array([r["conditional_" + k] for r in adj])[:, None] for k in ["effect", "se", "p"]
        ]
        u = summary_stats(adj, y, v, p)
    else:
        u = {}
    out["conditional_n"] = len(adj)
    for k in ["p", "direction", "p_tissue", "dir_tissue"]:
        out["conditional_" + k] = u[k][0] if k in u and isinstance(u[k], np.ndarray) else ""
    # A sensitivity pass that requires the local direction to survive every donor deletion,
    # plus every member deletion in a program. No additional hypothesis testing on deletions.
    keep = np.array([bool(r["loo_donor"]) and r["loo_gene"] != 0 for r in rs], dtype=bool)
    y, v, p = [np.array([r[k] for r in rs])[:, None] for k in ["effect", "se", "p"]]
    p[~keep] = 1.0
    u = summary_stats(rs, y, v, p)
    out["deletion_p_tissue"] = u["p_tissue"][0] if isinstance(u["p_tissue"], np.ndarray) else ""
    out["deletion_dir_tissue"] = (
        u["dir_tissue"][0] if isinstance(u["dir_tissue"], np.ndarray) else ""
    )
    return out


def run():
    main = [r for r in read("registry.tsv") if r["main"] == "1"]
    jobs = sorted({r["contrast"] for r in main})
    genes = set(GEN) | set(REN) | set(itertools.chain.from_iterable(PAN.values()))
    old = {
        (v["contrast"], v["lineage"], v["program"]): v
        for v in read(F / "analysis/programs.tsv")
        if v["level"] == "broad"
    }
    local = []
    comps = []
    progs = []
    samp = []
    same = 0
    partial = 0
    for job in jobs:
        (path,) = [
            p / job
            for p in (A / "analysis", B / "analysis", F / "geo/analysis", F / "extra/analysis")
            if (p / job / "counts.npz").is_file()
        ]
        labels = list(read(path / "pseudobulk.tsv"))
        qc = {r["donor"]: r for r in read(path / "qc.tsv") if int(r["kept"]) >= 100}
        sym = [r["symbol"] for r in read(path / "features.tsv.gz")]
        freq = Counter(sym)
        ref = {g: j for j, g in enumerate(sym) if g in genes and freq[g] == 1}
        d = load_npz(path / "counts.npz")
        assert d.shape == (len(labels), len(sym))
        sub = d[:, list(ref.values())].toarray()
        target = list(ref)
        adj = next(read(path / "summary.tsv"))["adjust"]
        print(job, len(qc), len(target), adj, flush=True)
        for r in [v for v in main if v["contrast"] == job]:
            lin = r["lineage"]
            meta = {
                k: r[k]
                for k in (
                    "id",
                    "lineage",
                    "disease_id",
                    "contrast",
                    "organ",
                    "project",
                    "tissue",
                    "n1",
                    "n0",
                )
            }
            ix = [
                i
                for i, a in enumerate(labels)
                if a["donor"] in qc
                and a["lineage"] == lin
                and int(a["cells"]) >= 20
                and int(a["umi"]) >= 10000
            ]
            b = [labels[i] for i in ix]
            n = len(ix)
            assert n == len(set(v["donor"] for v in b)) == int(r["n1"]) + int(r["n0"]) and sum(
                v["arm"] == "case" for v in b
            ) == int(r["n1"])
            total = np.array([int(qc[v["donor"]]["kept"]) for v in b])
            cnt = np.array([int(v["cells"]) for v in b])
            lib = np.array([int(v["umi"]) for v in b])
            assert np.array_equal(d[ix].sum(1).A1, lib)
            xx = matrix(b, adj)
            xx2 = np.column_stack([xx, np.log((cnt + 0.5) / (total - cnt + 0.5))])
            ys = {g: np.log2(1 + 1e6 * sub[ix, k] / lib) for k, g in enumerate(target)}
            passing = {g for g in ys if (ys[g] > 0).sum() >= max(3, 0.2 * n)}
            eligible = {
                k: g
                for k, g in PAN.items()
                if all(a in ys for a in g) and sum(a in passing for a in g) >= 0.7 * len(g)
            }
            table = {
                **ys,
                **{"@" + k: np.mean([ys[g] for g in gs], axis=0) for k, gs in eligible.items()},
                "#": 100 * cnt / total,
            }
            est = fit(table, xx)
            conditional = fit(table, xx2)
            f = est.get("#", {})
            comps.append(
                dict(
                    **meta,
                    adjust=adj,
                    **{
                        "matched_" + k: smallget(f, k)
                        for k in ["effect", "lo", "hi", "p", "loo_donor"]
                    },
                    **{k: v for k, v in r.items() if k.startswith("fraction_")},
                )
            )
            for i, a in enumerate(b):
                samp.append(
                    dict(
                        model=r["id"],
                        donor=a["donor"],
                        arm=a["arm"],
                        cells=cnt[i],
                        retained=total[i],
                        umi=lib[i],
                        fraction_pp=100 * cnt[i] / total[i],
                        **{k: (table["@" + k][i] if k in eligible else "") for k in PAN},
                    )
                )
            for kind, feats, out in [("gene", sorted(genes), local), ("program", PAN, progs)]:
                for g in feats:
                    tag = "@" + g if kind == "program" else g
                    expected = len(PAN[g]) if kind == "program" else 1
                    ng = sum(h in ys for h in PAN[g]) if kind == "program" else int(g in ys)
                    nd = (
                        sum(h in passing for h in PAN[g])
                        if kind == "program"
                        else int(g in passing)
                    )
                    status = "ok"
                    if ng < expected:
                        status = "not_all_genes_unique"
                    elif nd < 0.7 * expected:
                        status = "low_detection"
                    elif tag not in est:
                        status = "high_leverage_or_no_variance"
                    e = est[tag] if status == "ok" else {}
                    c = conditional.get(tag, {}) if e else {}
                    oldrow = old.get((job, lin, g), {})
                    loo = ""
                    if kind == "program" and e:
                        ge = (np.linalg.pinv(xx) @ np.column_stack([ys[h] for h in PAN[g]]))[1]
                        loo = int(((e["effect"] * ng - ge) * e["effect"] > 0).all())
                        if oldrow and int(oldrow["n_genes"]) == ng:
                            np.testing.assert_allclose(
                                [float(oldrow[k]) for k in ("effect", "se", "p")],
                                [e[k] for k in ("effect", "se", "p")],
                                rtol=1e-8,
                                atol=1e-10,
                            )
                            same += 1
                        elif oldrow:
                            partial += 1
                    out.append(
                        dict(
                            kind=kind,
                            feature=g,
                            **meta,
                            status=status,
                            n_defined=expected,
                            n_present=ng,
                            n_detected=nd,
                            **{
                                k: smallget(e, k)
                                for k in [
                                    "effect",
                                    "se",
                                    "lo",
                                    "hi",
                                    "p",
                                    "loo_donor",
                                    "loo_low",
                                    "loo_high",
                                ]
                            },
                            loo_gene=loo,
                            **{
                                "conditional_" + k: smallget(c, k)
                                for k in ["effect", "se", "lo", "hi", "p", "loo_donor"]
                            },
                            prior_n=oldrow.get("n_genes", ""),
                            prior_effect=oldrow.get("effect", ""),
                        )
                    )
    adjust(comps, "matched_p", "matched_q")
    adjust(comps, "fraction_p", "fraction_q_primary")
    write("composition.tsv", comps)
    write("donor_scores.tsv.gz", samp)
    for kind, rows in [("programs", progs), ("genes", local)]:
        adjust(rows)
        adjust(rows, "conditional_p", "conditional_q")
        write("donor_" + kind + ".tsv.gz", rows)
        grouped = defaultdict(list)
        for r in rows:
            grouped[r["lineage"], r["feature"]].append(r)
        out = []
        for (l, g), rs in sorted(grouped.items()):
            z = summarize(rs, l, g, kind)
            if z:
                out.append(z)
        correct(out)
        for j in ("conditional_p", "conditional_p_tissue", "deletion_p_tissue"):
            adjust(out, j, j.replace("_p", "_q"))
        write(
            "programs.tsv" if kind == "programs" else "donor_recurrence.tsv",
            sorted(out, key=lambda x: x["p"]),
        )
        print(
            kind,
            len(rows),
            Counter(r["status"] for r in rows),
            len(out),
            Counter(
                k
                for k in ("q", "q_tissue", "conditional_q_tissue", "deletion_q_tissue")
                for r in out
                if r[k] != "" and r[k] < 0.05
            ),
        )
    print("Old complete program fits exactly reconciled:", same, "partial replaced:", partial)


if __name__ == "__main__":
    run()
