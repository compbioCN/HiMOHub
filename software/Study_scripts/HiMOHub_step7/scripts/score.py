from meta import *
from concurrent.futures import ProcessPoolExecutor

progs = {a["program"]: a for a in read("atlas/programs.tsv")}
features = {k: v["top30"].split("|") for k, v in progs.items()}
member = defaultdict(set)
for x in read("atlas/members.tsv"):
    member[x["program"]].add(x["source_block"])
bg = [x["gene"] for x in read("matrix/background.tsv")]
profiles = group(read("matrix/profiles.tsv.gz"), "dataset", "label")


def design(z, m):
    case = np.array([a["arm"] == "case" for a in m])
    if z["adjust"] == "paired" or z["adjust"] == "pair":
        b = defaultdict(dict)
        for i, a in enumerate(m):
            b[a["pair"]][a["arm"]] = i
        u = np.array(
            [[x["case"], x["control"]] for x in b.values() if "case" in x and "control" in x], int
        ).reshape(-1, 2)
        return u
    return np.column_stack([np.ones(len(m)), case, matrix(m, z["adjust"])[:, 1:]])


def regress(D, Y, pair=False):
    if pair:
        y = Y[D[:, 0]] - Y[D[:, 1]]
        x = np.ones((len(y), 1))
        idx = 0
    else:
        y = Y
        x = D
        idx = 1
    J = np.linalg.pinv(x)
    coef = J @ y
    b = coef[idx]
    df = len(x) - np.linalg.matrix_rank(x)
    l = (x * J.T).sum(1)
    sing = l > 1 - 1e-7
    if (
        df < 2
        or np.any(abs(J[idx, sing]) > 1e-7)
        or not np.allclose((J @ x)[idx], np.eye(x.shape[1])[idx])
    ):
        return
    l[sing] = 0
    res = J[idx, :, None] * (y - x @ coef) / (1 - l[:, None])
    se = res.std(0, ddof=0) * 0 + np.sqrt((res**2).sum(0))
    if pair:
        se = y.std(0, ddof=1) / np.sqrt(len(x))
    ci = t.ppf(0.975, df) * se
    p = 2 * t.sf(abs(b) / np.maximum(se, 1e-12), df)
    loo = b - res
    return [
        dict(
            beta=b[i],
            se=se[i],
            lo=b[i] - ci[i],
            hi=b[i] + ci[i],
            p=p[i],
            loo_min=min(loo[:, i]),
            loo_max=max(loo[:, i]),
        )
        for i in range(len(b))
    ]


def work(arg):
    key, j, d = arg
    z, m, q, g, C = prepare(arg)
    name = pref(key, j)
    loc = {x: i for i, x in enumerate(g)}
    used = sorted({x for vv in features.values() for x in vv if x in loc})
    index = {x: i for i, x in enumerate(used)}
    X = C[:, [loc[x] for x in used]].toarray()
    b = np.load("matrix/" + name + ".npz")["X"]
    V = np.empty(X.shape, "f")
    for i, b1 in enumerate(b):
        h = np.sort(b1)
        V[i] = 50 * (np.searchsorted(h, X[i]) + np.searchsorted(h, X[i], side="right")) / len(h)
    ids = {k: [index[a] for a in v if a in index] for k, v in features.items()}
    Y = np.column_stack([V[:, v].mean(1) for v in ids.values()])
    nms = list(ids)
    np.savez_compressed(
        "matrix/" + name + ".mp.npz", score=Y, mapped=[len(z) for z in ids.values()]
    )
    tests = (
        {r["lineage"]: r for r in read(d / "main_tests.tsv")}
        if (d / "main_tests.tsv").exists()
        else {}
    )
    st = []
    fx = []
    scores = []
    for l in sorted(set(x["lineage"] for x in m)):
        rows = profiles[name, l]
        par = rows[0]["lineage"]
        level = rows[0]["level"]
        ok = [int(x["row"]) for x in rows if int(x["passed"])]
        if not ok:
            continue
        tgt = [k for k in features if progs[k]["lineage"] == par] if level != "mixed" else nms
        obs = [m[i] for i in ok]
        cp = Counter(x["arm"] for x in obs)
        pair = z["adjust"] in ("paired", "pair")
        notice = (
            "descriptive"
            if desc(key, j) or key == "sens"
            else "ok"
            if tests.get(l, {}).get("status") == "ok"
            else "insufficient"
        )
        model = design(z, obs) if notice == "ok" else None
        ne, nr = (
            (len(model), len(model)) if pair and model is not None else (cp["case"], cp["control"])
        )
        if notice == "ok" and (ne != int(tests[l]["n1"]) or nr != int(tests[l]["n0"])):
            notice = "n_mismatch"
        if notice == "ok":
            e = regress(model, Y[ok].astype("d"), pair)
            if e is None:
                notice = "confounded"
            if not pair:
                Z = np.c_[
                    model,
                    np.log([int(x["umi"]) for x in obs]),
                    np.log(
                        [
                            (int(x["cells"]) + 0.5)
                            / (int(q[x["donor"]]["kept"]) - int(x["cells"]) + 0.5)
                            for x in obs
                        ]
                    ),
                ]
                extra = regress(Z, Y[ok].astype("d")) if level != "mixed" else None
            else:
                extra = None
        st.append(
            dict(
                dataset=name,
                label=l,
                n1=ne,
                n0=nr,
                status=notice,
                original_n1=tests.get(l, {}).get("n1", ""),
                original_n0=tests.get(l, {}).get("n0", ""),
            )
        )
        for k in tgt:
            r = nms.index(k)
            ix = ids[k]
            detect = ((X[ok][:, ix] > 0).mean(0) >= 0.2).sum()
            if len(ix) < 24 or detect < 15:
                continue
            scope = "training_source" if origin(j) in member[k] else "external"
            if notice == "ok":
                aux = extra[r] if extra else {}
                fx.append(
                    dict(
                        program=k,
                        dataset=name,
                        contrast=j,
                        source_block=origin(j),
                        project=z["source"],
                        disease_id=z["disease_id"],
                        tissue=z["tissue"],
                        level=level,
                        label=l,
                        group_name=populations(l),
                        lineage=par,
                        scope=scope,
                        n1=ne,
                        n0=nr,
                        mapped=len(ix),
                        detected=detect,
                        adjust=z["adjust"],
                        **e[r],
                        conditional=aux.get("beta", ""),
                        p_conditional=aux.get("p", ""),
                    )
                )
    print(name, len(fx), flush=True)
    return fx, st


if __name__ == "__main__":
    with ProcessPoolExecutor(7) as pool:
        r = list(pool.map(work, folders()))
    out = sum([v[0] for v in r], [])
    st = sum([v[1] for v in r], [])
    adjust(out, "p", "q_all")
    for _, a in group(out, "level", "scope").items():
        adjust(a, "p", "q_layer")
        adjust(a, "p_conditional", "q_conditional")
    save("atlas/effects.tsv", out)
    save("atlas/tests.tsv", st)
    print(Counter(x["status"] for x in st), len(out))
