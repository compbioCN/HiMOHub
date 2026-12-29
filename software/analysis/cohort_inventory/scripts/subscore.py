"""Project fixed state subprograms into all compatible donor-by-state strata."""

from states import *
from score import design, regress

programs = list(read("states/subprograms.tsv"))
memb = group(read("states/submembers.tsv"), "subprogram")
trainers = {k: set(r["block"] for r in v) for (k,), v in memb.items()}


def run(f):
    lin, j = f.name.split(".")[:2]
    key, _, d, z, _ = targets[j]
    sub = [q for q in programs if q["state"].split(".")[0] == lin]
    if not sub:
        return [], []
    x, m, use, idx = unpack(cache / (lin + "." + j + ".sub.npz"))
    v = np.load(f)
    assert np.array_equal(idx, v["idx"])
    lab = v["state"]
    K = int(lab.max())
    ann = list(read(d / "cell_types.tsv"))
    m0 = {a["donor"]: a for a in read(d / "pseudobulk.tsv") if a["lineage"] == lin}
    ok = {r["donor"] for r in read(d / "qc.tsv") if int(r["kept"]) >= 100}
    don, inv = np.unique(np.array([a["donor"] for a in ann])[m[:, 1]], return_inverse=True)
    A = sp.csr_matrix(
        (np.ones(len(m)), (inv * K + lab - 1, np.arange(len(m)))), shape=(len(don) * K, len(m))
    )
    lib = A @ m[:, 2]
    count = A.sum(1).A1
    Y = A @ x
    measured = np.load(cache / (j + ".npz"))["mapped"]
    mp = {panel[i]: i for i in measured}
    out = []
    scores = []
    for p in sub:
        state = p["state"]
        h = int(state.split(".")[1]) - 1
        if h >= K:
            continue
        ix = [
            i * K + h
            for i, pt in enumerate(don)
            if pt in ok and count[i * K + h] >= 20 and lib[i * K + h] >= 10000
        ]
        if not ix:
            continue
        meta = [m0[don[i // K]] for i in ix]
        g = [mp[a] for a in p["top30"].split("|") if a in mp]
        if len(g) < 24:
            continue
        cnt = Y[ix][:, g]
        val = np.log2(1 + 1.0e6 * cnt.sum(1).A1 / lib[ix])
        scores.extend(
            dict(
                contrast=j,
                state=state,
                subprogram=p["subprogram"],
                donor=a["donor"],
                arm=a["arm"],
                cells=int(count[i]),
                umi=int(lib[i]),
                mapped=len(g),
                score=v,
            )
            for a, i, v in zip(meta, ix, val)
        )
        nc = sum(a["arm"] == "case" for a in meta)
        if min(nc, len(meta) - nc) < 4 or j == "Pulp":
            continue
        D = design(z, meta)
        paired = z["adjust"] in ["pair", "paired"]
        if paired and len(D) < 4:
            continue
        if sum(cnt.getnnz(0) >= len(meta) * 0.20) < 15:
            continue
        r = regress(D, val[:, None], paired)
        if not r or r[0]["se"] < 1.0e-10:
            continue
        out.append(
            dict(
                contrast=j,
                project=z["source"],
                source_block=origin(j),
                disease_id=z["disease_id"],
                tissue=z["tissue"],
                lineage=lin,
                state=state,
                subprogram=p["subprogram"],
                scope="training_source"
                if origin(j) in trainers[p["subprogram"]]
                else "outside_training",
                mapped=len(g),
                n1=len(D) if paired else nc,
                n0=len(D) if paired else len(meta) - nc,
                adjust=z["adjust"],
                **r[0],
            )
        )
    return out, scores


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as e:
        r = list(e.map(run, sorted(cache.glob("*.labels.npz"))))
    a, b = [list(itertools.chain.from_iterable(q)) for q in zip(*r)]
    adjust(a)
    save("states/subeffects.tsv", a)
    save("states/subscores.tsv.gz", b)
    print(len(a), len(b), Counter(x["scope"] for x in a if x["q"] < 0.05))
