from bc import *
from scipy.sparse import csr_matrix


def res(x, c):
    z = rankdata(x, axis=0)
    y = z - c @ (np.linalg.pinv(c) @ z)
    return y / np.maximum(np.linalg.norm(y, axis=0), 1e-7)


def run():
    ref = defaultdict(list)
    for v in rows("reference.tsv"):
        ref[v["lineage"]].append(v["gene"])
    old = defaultdict(list)
    for r in rows(B / "multi/spatial_panel_spots.tsv.gz"):
        if r["project"] == "GSE206621":
            old[r["gsm"]].append(r)
    local = []
    summary = []
    maps = []
    for sid, ls in itertools.groupby(rows("oral_counts.tsv.gz"), lambda r: r["gsm"]):
        d = list(ls)
        bypos = {(int(v["r"]), int(v["c"])): i for i, v in enumerate(d)}
        n = len(d)
        assert len(bypos) == n == len(old[sid])
        edges = [
            (i, bypos[r + a, c + b])
            for (r, c), i in bypos.items()
            for a, b in [(0, 2), (0, -2), (1, 1), (1, -1), (-1, -1), (-1, 1)]
            if (r + a, c + b) in bypos
        ]
        i, j = map(np.array, zip(*edges))
        adj = csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
        deg = np.diff(adj.indptr)
        assert np.array_equal(adj.toarray(), adj.toarray().T)

        def vals(gs):
            return np.array([[int(r[g]) for g in gs] for r in d])

        var = np.array([int(r["umi"]) for r in d])
        tissue = d[0]["status"]
        tech = d[0]["technology"]
        overlap = [g for g in targets if g in old[sid][0] and d[0][g] != ""]
        for k, prev in enumerate(old[sid]):
            assert var[k] == int(prev["total_umi"]) and (
                int(prev["array_row"]),
                int(prev["array_col"]),
            ) == (int(d[k]["r"]), int(d[k]["c"]))
            for u in overlap:
                assert int(prev[u]) == int(d[k][u])
        allgenes = sorted(targets)
        g = [v for v in allgenes if d[0][v] != ""]
        ct = vals(g)
        score = np.log1p(1e4 * ct / var[:, None])
        detections = (ct > 0).sum(0)
        s = {}
        usable = {}
        marg = {}
        for k, gg in ref.items():
            gg = [u for u in gg if d[0][u] != ""]
            a = vals(gg)
            marg[k] = len(gg)
            s[k] = np.stack(
                [
                    np.log1p(1e4 * a[:, idx] / var[:, None]).mean(1)
                    for idx in (slice(None), slice(None, None, 2), slice(1, None, 2))
                ],
                1,
            )
            usable[k] = (a.sum(1) > 0).sum() >= 10 and len(gg) >= 6
        for t0, v in enumerate(d):
            maps.append(
                dict(
                    gsm=sid,
                    status=tissue,
                    technology=tech,
                    r=v["r"],
                    c=v["c"],
                    degree=deg[t0],
                    umi=v["umi"],
                    **{k: vv[t0, 0] if usable[k] else "" for k, vv in s.items()},
                )
            )
        # Rank residuals adjusted for depth and its square. No p values from correlated spots.
        r = rankdata(var) / n
        X = np.column_stack((np.ones(n), r, r * r))
        z = res(score, X)
        ok = deg >= 2
        for k in ref:
            value = res(s[k], X).T @ z
            nbr = (adj @ s[k][:, 0]) / np.maximum(1, deg)
            cor = res(nbr[ok], X[ok]) @ res(score[ok], X[ok])
            for a0, v in enumerate(g):
                good = detections[a0] >= 10 and usable[k]
                local.append(
                    dict(
                        gsm=sid,
                        status=tissue,
                        technology=tech,
                        gene=v,
                        lineage=k,
                        n_spots=n,
                        n_marker=marg[k],
                        detected=detections[a0],
                        estimate=int(good),
                        rho=value[0, a0] if good else "",
                        odd=value[1, a0] if good else "",
                        even=value[2, a0] if good else "",
                        neighbor=cor[a0] if good and (ct[ok, a0] > 0).sum() >= 10 else "",
                    )
                )
        print(sid, n, len(overlap), len(g), sum(usable.values()), len(i) // 2, flush=True)
    write("oral_scores.tsv.gz", maps)
    write("oral_sections.tsv.gz", local)
    group = defaultdict(list)
    for v in local:
        group[v["gene"], v["lineage"]].append(v)
    for g, l in itertools.product(sorted(targets), sorted(ref)):
        d = group[g, l]
        cases = [v for v in d if v["status"] == "disease" and v["estimate"]]
        control = [
            v for v in d if v["technology"] == "FFPE" and v["status"] == "Health" and v["estimate"]
        ]
        adjacent = [v["neighbor"] for v in cases if v["neighbor"] != ""]
        rho = [v["rho"] for v in cases]
        same = sum(min(v["rho"], v["odd"], v["even"]) > 0 for v in cases)
        summary.append(
            dict(
                gene=g,
                focus=lab(g),
                lineage=l,
                ffpe_disease_n=len(cases),
                positive=sum(x > 0 for x in rho),
                positive_halves=same,
                median=np.median(rho) if rho else "",
                minimum=min(rho) if rho else "",
                maximum=max(rho) if rho else "",
                n_neighbor=len(adjacent),
                median_neighbor=np.median(adjacent) if adjacent else "",
                positive_neighbor=sum(x > 0 for x in adjacent),
                ffpe_healthy=control[0]["rho"] if control else "",
                descriptive_consistency=int(same == 3 and sum(x > 0 for x in adjacent) == 3),
            )
        )
    write("oral_neighborhood.tsv", summary)
    print(
        "all three positive and both halves and neighbor",
        sum(v["descriptive_consistency"] for v in summary),
    )
    print(
        "saliva",
        [
            (v["gene"], v["lineage"], round(v["median"], 3))
            for v in summary
            if v["gene"] in saliva and v["descriptive_consistency"] and v["median"] > 0.2
        ],
    )


if __name__ == "__main__":
    run()
