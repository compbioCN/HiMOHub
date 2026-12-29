"""Within-person disease × lineage interactions among target genes and complete programs."""

from donors import *


def run_pairs():
    main = [r for r in read("registry.tsv") if r["main"] == "1"]
    jobs = sorted({r["contrast"] for r in main})
    genes = set(GEN) | set(REN) | set(itertools.chain.from_iterable(PAN.values()))
    design = []
    rows = []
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
        sel = d[:, list(ref.values())].toarray()
        target = list(ref)
        adj = next(read(path / "summary.tsv"))["adjust"]
        rmap = {r["lineage"]: r for r in main if r["contrast"] == job}
        idx = defaultdict(dict)
        for j, v in enumerate(labels):
            if v["donor"] in qc and int(v["cells"]) >= 20 and int(v["umi"]) >= 10000:
                idx[v["lineage"]][v["donor"]] = j
        for u, v in itertools.combinations(sorted(rmap), 2):
            donors = sorted(set(idx[u]) & set(idx[v]))
            b = [qc[i] for i in donors]
            n1 = sum(t["arm"] == "case" for t in b)
            n0 = len(b) - n1
            meta = dict(
                contrast=job,
                project=rmap[u]["project"],
                disease_id=rmap[u]["disease_id"],
                organ=rmap[u]["organ"],
                first=u,
                second=v,
                id1=rmap[u]["id"],
                id2=rmap[v]["id"],
                n1=n1,
                n0=n0,
            )
            log = dict(**meta, status="not_enough_shared_donors", n_gene=0, n_program=0)
            design.append(log)
            if min(n1, n0) < 5:
                continue
            x = matrix(b, adj)
            z = []
            for k in (u, v):
                ix = [idx[k][i] for i in donors]
                lib = np.array([int(labels[i]["umi"]) for i in ix])
                z.append({g: np.log2(1 + 1e6 * sel[ix, h] / lib) for h, g in enumerate(target)})
            ok = {g for g in target if all((m[g] > 0).sum() >= max(3, len(b) * 0.2) for m in z)}
            programs = [
                p
                for p, g in PAN.items()
                if all(h in target for h in g) and sum(h in ok for h in g) >= 0.7 * len(g)
            ]
            for p in programs:
                for m in z:
                    m["@" + p] = np.mean([m[g] for g in PAN[p]], axis=0)
            keys = sorted(ok) + ["@" + p for p in programs]
            if not keys:
                log["status"] = "low_detection"
                continue
            y = {g: z[0][g] - z[1][g] for g in keys}
            results = fit(y, x)
            if not results:
                log["status"] = "high_leverage_or_confounded"
                continue
            w = np.linalg.pinv(x)[1]
            log["status"] = "ok"
            for g, est in results.items():
                kind = "program" if g.startswith("@") else "gene"
                log["n_" + kind] += 1
                a = w @ z[0][g]
                c = w @ z[1][g]
                assert abs(a - c - est["effect"]) < 1e-8
                rows.append(
                    dict(**meta, kind=kind, feature=g.lstrip("@"), effect1=a, effect2=c, **est)
                )
    for k in ("gene", "program"):
        adjust([r for r in rows if r["kind"] == k])
    write("interaction_design.tsv", design)
    write("interactions.tsv.gz", rows)
    print(
        "pairs",
        Counter(r["status"] for r in design),
        "features",
        Counter(r["kind"] for r in rows),
        "sig",
        Counter(r["kind"] for r in rows if r["q"] < 0.05),
    )
    for r in rows:
        if (
            (r["first"], r["second"]) == ("Epithelial", "MonoMac") and r["feature"] == "Myeloid"
        ) or ((r["first"], r["second"]) == ("MonoMac", "T") and r["feature"] == "STAT1"):
            print(r["contrast"], r["feature"], r["n1"], r["n0"], r["effect1"], r["effect2"], r["q"])


if __name__ == "__main__":
    run_pairs()
