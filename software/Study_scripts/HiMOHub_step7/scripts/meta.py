from common import *
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy import sparse
from scipy.stats import hypergeom

units = {a["job"]: a for a in read("inventory/jobs.tsv")}


def origin(job):
    return units[job]["block"] if job in units else job


def panel(rows):
    # One vote per related source block, averaging all component ranks within that block.
    W = Counter()
    occ = Counter()
    for _, a in group(rows, "block").items():
        val = Counter()
        for x in a:
            val.update({t: (50 - i) / 50 / len(a) for i, t in enumerate(x["genes"].split("|"))})
        occ.update(val.keys())
        W.update(val)
    return sorted(W, key=lambda i: (-occ[i], -W[i], i))[:30], W, occ


def main():
    local = list(read("modules/local.tsv.gz"))
    out = []
    alloc = []
    probes = []
    overlap = []
    for r in local:
        r["block"] = origin(r["contrast"])
    old = {x["program"]: x["top30"].split("|") for x in read(S / "atlas/programs.tsv")}
    for (lin,), a in group(local, "lineage").items():
        if len(a) < 2:
            continue
        union = sorted({w for x in a for w in x["genes"].split("|")[:30]})
        ix = {k: i for i, k in enumerate(union)}
        idx = [ix[k] for x in a for k in x["genes"].split("|")[:30]]
        H = sparse.csr_matrix(
            (np.ones(len(idx)), (np.repeat(np.arange(len(a)), 30), idx)), shape=(len(a), len(ix))
        )
        sim = (H @ H.T).toarray()
        L = linkage(squareform(30 - sim), method="average")
        rank = 0
        parts = defaultdict(list)
        for i, k in enumerate(fcluster(L, 25, criterion="distance")):
            parts[k].append(i)
        for ids in sorted(
            parts.values(),
            key=lambda ids: (-len(set(a[i]["block"] for i in ids)), -len(ids), ids[0]),
        ):
            rr = [a[i] for i in ids]
            gr = group(rr, "block")
            if len(gr) < 2:
                continue
            top, w, c = panel(rr)
            reps = sum(c[g] >= 2 for g in top)
            if reps < 7:
                continue
            rank += 1
            name = f"MP_{lin}_{rank:02d}"
            held = []
            loo = []
            for (b,), xx in gr.items():
                other = [v for v in rr if v["block"] != b]
                g, _, _ = panel(other)
                h = max(len(set(g) & set(x["genes"].split("|")[:30])) for x in xx)
                held.append(h)
                loo.append(len(set(top) & set(g)))
                overlap.append(
                    dict(program=name, block=b, recovery=h, retained=loo[-1], genes="|".join(g))
                )
            for r in rr:
                alloc.append(
                    dict(
                        program=name,
                        component=r["component"],
                        dataset=r["dataset"],
                        source_block=r["block"],
                        level=r["level"],
                        label=r["label"],
                        group_name=r["group_name"],
                        n=r["n"],
                        overlap=len(set(r["genes"].split("|")[:30]) & set(top)),
                    )
                )
            for i, g in enumerate(top):
                probes.append(
                    dict(program=name, gene=g, position=i + 1, votes=c[g], weight=w[g] / len(gr))
                )
            a0, b0 = max((len(set(v) & set(top)), k) for k, v in old.items())
            sub = [x for x in rr if x["level"] == "subtype"]
            out.append(
                dict(
                    program=name,
                    lineage=lin,
                    blocks=len(gr),
                    datasets=len(group(rr, "dataset")),
                    diseases=len(group(rr, "disease_id")),
                    broad_blocks=len(group([x for x in rr if x["level"] == "broad"], "block")),
                    fine_blocks=len(group(sub, "block")),
                    subtypes=len(group(sub, "label")),
                    members=len(ids),
                    voted_genes=reps,
                    drop_min=min(held),
                    drop_median=np.median(held),
                    stable=int(len(gr) >= 3 and min(held) >= 5),
                    previous=b0 if a0 else "",
                    overlap_previous=a0,
                    top30="|".join(top),
                )
            )
    save("atlas/programs.tsv", out)
    save("atlas/members.tsv", alloc)
    save("atlas/weights.tsv", probes)
    save("atlas/drop_source.tsv", overlap)
    print(
        "n, stable, fine",
        len(out),
        sum(x["stable"] for x in out),
        sum(x["fine_blocks"] >= 2 for x in out),
    )
    print(Counter(x["lineage"] for x in out))


if __name__ == "__main__":
    main()
