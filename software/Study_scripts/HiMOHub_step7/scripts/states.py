from live import *
from meta import origin
from scipy.spatial.distance import cdist
from scipy.cluster.vq import kmeans2
from concurrent.futures import ProcessPoolExecutor

pmap = {x["program"]: x for x in read("atlas/programs.tsv")}
parents = [
    "MonoMac",
    "T",
    "B",
    "NK",
    "DC",
    "Epithelial",
    "Fibroblast",
    "Endothelial",
    "Mural",
    "Plasma",
    "Mast",
    "Neuron",
    "Astrocyte",
    "Oligodendrocyte",
    "Microglia",
    "OPC",
]
heldout = "--exclude-programs" in sys.argv
outdir = "omitted/" if heldout else "states/"
Path(outdir).mkdir(exist_ok=True)
if heldout:
    parents = ["T", "B", "MonoMac", "Epithelial", "NK"]
    omitted = {
        g
        for name in ["MP_T_01", "MP_B_01", "MP_MonoMac_01", "MP_NK_01", "MP_Epithelial_01"]
        for g in pmap[name]["top30"].split("|")
    }
    save("omitted/exclusion.tsv", [dict(gene=g) for g in sorted(omitted)])


def unpack(p):
    a = np.load(p)
    md = a["meta"]
    x = sp.csr_matrix(
        (a["data"].astype("f"), a["indices"].astype("i4"), a["indptr"]), shape=(len(md), len(panel))
    )
    return x, md, a["unique"], a["idx"]


def technical(m):
    return np.column_stack(
        (np.ones(len(m)), np.log(m[:, 2]), np.log(m[:, 3]), m[:, 4] / m[:, 2])
    ).astype("f")


def normcell(y, lib):
    return np.log1p(y * (1.0e4 / lib.astype("f")[:, None]))


def proj(Q, basis):
    y = Q @ basis
    return y / np.maximum(1.0, np.linalg.norm(y, axis=1)[:, None])


def fit_k(P, seed0):
    trials = []
    rng = np.random.default_rng(seed0)
    for k in [3, 4, 5, 6, 7]:
        c, lab = kmeans2(P, k, iter=30, minit="++", seed=rng)
        lab = cdist(P, c).argmin(1)
        freq = np.bincount(lab, minlength=k) / len(lab)
        scores = []
        for b in range(5):
            c1, _ = kmeans2(
                P[rng.choice(len(P), int(0.75 * len(P)), replace=False)],
                k,
                iter=22,
                minit="++",
                seed=rng,
            )
            l = cdist(P, c1).argmin(1)
            conf = np.bincount(lab * k + l, minlength=k * k).reshape(k, k)
            i, j = linear_sum_assignment(-conf)
            scores.append(np.mean(2 * conf[i, j] / np.maximum(1, conf.sum(1)[i] + conf.sum(0)[j])))
        trials.append(
            (dict(k=k, min_frequency=min(freq), median_f1=np.median(scores), min_f1=min(scores)), c)
        )
    ok = [v for v in trials if v[0]["median_f1"] >= 0.75 and v[0]["min_frequency"] >= 0.025]
    take = ok[-1] if ok else max(trials, key=lambda v: v[0]["median_f1"])
    return [
        dict(**r, chosen=int(r == take[0]), stable=int(bool(ok) and r == take[0]))
        for r, c in trials
    ], take[1]


def train(lin):
    rng = np.random.default_rng(seed("sample" + lin))
    parts = {}
    blocks = {}
    mw = []
    mapped = np.ones(len(panel), bool)
    for f in sorted(cache.glob(lin + ".*.sub.npz")):
        j = f.name.split(".")[1]
        x, m, use, idx = unpack(f)
        k, _, d, z, _ = targets[j]
        ann = list(read(d / "cell_types.tsv"))
        elig = np.flatnonzero(use)
        # Allow a new label assignment in small projects but prevent them from fitting a basis.
        if len(elig) < 120:
            continue
        donor = np.array([a["donor"] for a in ann])[m[elig, 1]]
        _, g, c = np.unique(donor, return_inverse=True, return_counts=True)
        n = min(len(elig), 3000, 180 * len(c))
        sel = rng.choice(elig, n, replace=False, p=(1 / c[g]) / len(c))
        Y = normcell(x[sel].toarray(), m[sel, 2])
        W = technical(m[sel])
        b = np.linalg.pinv(W) @ Y
        Q = Y - W @ b
        parts[j] = (b, sel)
        blocks[j] = Q
        mw.append(Y)
        mapped &= np.isin(np.arange(len(panel)), np.load(cache / (j + ".npz"))["mapped"])
    if len(parts) < 2 or sum(map(len, blocks.values())) < 500:
        return
    Q = np.vstack(list(blocks.values()))
    Y = np.vstack(mw)
    sd = Q.std(0)
    valid = np.flatnonzero((np.sum(Y > 0, axis=0) >= len(Y) * 0.025) & mapped)
    if heldout:
        valid = np.array([g for g in valid if panel[g] not in omitted])
    if len(valid) < 35:
        return
    cv = np.zeros(len(sd))
    for s in np.array_split(valid[np.argsort(Y[:, valid].mean(0))], 10):
        if len(s):
            cv[s] = sd[s] / max(0.03, np.median(sd[s]))
    chosen = np.argsort(-cv)[: min(len(valid), 320)]
    scale = sd[chosen] + 0.08
    U = np.clip(Q[:, chosen] / scale, -5, 5)
    vals, pcs = np.linalg.eigh(U.T @ U)
    basis = pcs[:, -20:]
    P = proj(U, basis)
    trials, C = fit_k(P, seed(lin))
    K = len(C)
    lab = cdist(P, C).argmin(1)
    np.savez(
        outdir + lin + ".npz",
        chosen=chosen,
        genes=np.asarray(panel)[chosen],
        scale=scale,
        basis=basis,
        centroids=C,
        source_names=list(parts),
        coef=np.stack([b[:, chosen] for b, sel in parts.values()]),
    )
    keep = Q[:, chosen]
    state = []
    profiles = []
    annots = []
    stat = []
    spans = []
    training = []
    project = {}
    for i in range(K):
        s = lab == i
        df = (keep[s].mean(0) - keep[~s].mean(0)) / scale
        pos = np.argsort(-df)[:15]
        state.append(
            dict(
                state=lin + "." + str(i + 1),
                lineage=lin,
                fit_cells=sum(s),
                centroid_genes="|".join(panel[chosen[u]] for u in pos),
                top3="/".join(panel[chosen[u]] for u in pos[:3]),
                stability=next(a["median_f1"] for a in trials if a["chosen"]),
                stable=max(a["stable"] for a in trials),
            )
        )
        for r, h in enumerate(pos):
            profiles.append(
                dict(
                    state=state[-1]["state"],
                    gene=panel[chosen[h]],
                    position=r + 1,
                    residual_delta=df[h],
                    mean=Y[s, chosen[h]].mean(),
                    detection=(Y[s, chosen[h]] > 0).mean(),
                )
            )
    names = [k for k, v in pmap.items() if v["lineage"] == lin]
    gs = [set(pmap[k]["top30"].split("|")) for k in names]
    for f in sorted(cache.glob(lin + ".*.sub.npz")):
        j = f.name.split(".")[1]
        x, m, use, idx = unpack(f)
        k, _, d, z, _ = targets[j]
        ann = list(read(d / "cell_types.tsv"))
        mapped0 = np.load(cache / (j + ".npz"))["mapped"]
        info = [i for i, a in enumerate(ann) if a["lineage"] == lin]
        if j in parts:
            b, sel = parts[j]
        elif len(x.data) > 0 and len(m) >= 50:
            sel = []
            b = np.linalg.pinv(technical(m)) @ normcell(x.toarray(), m[:, 2])
        else:
            continue
        labels = np.empty(len(m), np.int16)
        pc = np.empty((len(m), 20), "f")
        for i in range(0, len(m), 20000):
            sl = slice(i, i + 20000)
            W = technical(m[sl])
            Y0 = normcell(x[sl][:, chosen].toarray(), m[sl, 2]) - W @ b[:, chosen]
            pc[sl] = proj(np.clip(Y0 / scale, -5, 5), basis)
            labels[sl] = cdist(pc[sl], C).argmin(1)
        if not heldout:
            np.savez(cache / f"{lin}.{j}.labels", idx=idx, state=labels + 1)
        if len(sel):
            assert np.all(
                lab[sum(len(v) for t, v in list(blocks.items())[: list(blocks).index(j)]) :][
                    : len(sel)
                ]
                == labels[sel]
            )
            for u in rng.choice(sel, min(len(sel), 900), replace=False):
                training.append(
                    dict(
                        contrast=j,
                        source_row=m[u, 0],
                        lineage=lin,
                        state=lin + "." + str(labels[u] + 1),
                        arm=ann[m[u, 1]]["arm"],
                        author=ann[m[u, 1]]["cell_type"],
                        **{"p" + str(i): round(float(v), 6) for i, v in enumerate(pc[u])},
                    )
                )
        # aggregate all eligible state profiles within specimen
        who = np.array([r["donor"] for r in ann])
        don = np.unique(who[m[:, 1]])
        inv = np.searchsorted(don, who[m[:, 1]])
        arm = {r["donor"]: r["arm"] for r in ann}
        u = inv * K + labels
        S = sp.csr_matrix((np.ones(len(m)), (u, np.arange(len(m)))), shape=(len(don) * K, len(m)))
        counts = (S @ x).toarray()
        sizes = S @ m[:, 2]
        cc = np.bincount(u, minlength=len(don) * K)
        nc = np.bincount(inv)
        for h, num in enumerate(cc):
            p0 = h // K
            pt = don[p0]
            r = dict(
                contrast=j,
                source_block=origin(j),
                lineage=lin,
                state=lin + "." + str(1 + h % K),
                donor=pt,
                arm=arm[pt],
                cells=int(num),
                parent_cells=nc[p0],
                fraction=num / nc[p0],
                state_umi=int(sizes[h]),
            )
            stat.append(r)
        for name, setg in zip(names, gs):
            hh = [h for h in mapped0 if panel[h] in setg]
            if len(hh) < 24:
                continue
            totals = counts[:, hh].sum(1)
            for h, num in enumerate(cc):
                if num > 0:
                    spans.append(
                        dict(
                            contrast=j,
                            state=lin + "." + str(1 + h % K),
                            donor=don[h // K],
                            program=name,
                            genes=len(hh),
                            module_umi=int(totals[h]),
                            umi=int(sizes[h]),
                        )
                    )
        for (u1, h), n in Counter(zip(m[:, 1], labels)).items():
            annots.append(
                dict(
                    contrast=j,
                    state=lin + "." + str(h + 1),
                    lineage=lin,
                    cell_type=ann[u1]["cell_type"],
                    donor=ann[u1]["donor"],
                    cells=n,
                )
            )
        project[j] = len(m)
    for a in trials:
        a["lineage"] = lin
    print(lin, len(parts), sum(project.values()), K, flush=True)
    return trials, state, profiles, stat, spans, training, annots


if __name__ == "__main__":
    with ProcessPoolExecutor(7) as pool:
        r = [x for x in pool.map(train, parents) if x]
    for f, arr in zip(
        [
            "k.tsv",
            "states.tsv",
            "markers.tsv",
            "composition.tsv.gz",
            "module_counts.tsv.gz",
            "coordinates.tsv.gz",
            "author.tsv.gz",
        ],
        zip(*r),
    ):
        save(outdir + f, itertools.chain.from_iterable(arr))
