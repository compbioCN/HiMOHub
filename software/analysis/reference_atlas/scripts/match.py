from units import *


def catalog():
    Q = []
    exclude = {}
    for p in ["rescue", "technical"]:
        exclude.update({v["file_id"]: v["reason"] for v in read(Path(p, "context_exclusions.tsv"))})
    for k, d in units().items():
        c = json.loads((cache(k) / "qc.json").read_text())
        p = c["project"]
        fi = c["file_id"]
        src = d.parts[0]
        c["source"] = src
        c["exclude"] = exclude.get(fi, "")
        if p == "GEO/GSE233145":
            c["exclude"] = "bronchial culture"
        if fi.startswith(("5f1c37", "94c01a")):
            c["exclude"] = (
                "IBDverse secondary release, overlapping samples, use primary annotated counts"
            )
        if c["nqc"] == 0:
            c["exclude"] = "no cells passed QC"
        c["priority"] = (
            0
            if src == "incoming" and fi[:6] not in ["57ef2a", "6083fd"]
            else 1
            if c["donors"]
            else 2
            if c["labels"]
            else 3
        ) + 4 * (c["scale"] != 0)
        Q.append(c)
    Q.sort(
        key=lambda x: (
            x["priority"],
            -int(x["labels"] > 0),
            -int(x["donors"] > 0),
            -x["mapped"],
            x["unit"],
        )
    )
    save("meta/library_qc.tsv", Q)
    return [x for x in Q if not x["exclude"]]


def loadpair(c):
    r = cache(c["unit"])
    df = pd.read_pickle(r / "obs.pkl")
    ix = np.flatnonzero(df.qc.values)
    return (
        np.load(r / "hash.npy")[ix],
        df.ncommon.to_numpy()[ix],
        df.donor.astype(object).values[ix],
        ix,
    )


def match(Q):
    N = sum(x["nqc"] for x in Q)
    hh = np.zeros((3, N), "u8")
    ng = np.zeros(N, "i4")
    ix = np.zeros(N, "i4")
    uidx = np.empty(N, "i4")
    ids = np.zeros(N, "i4")
    donors = {"": 0}
    start = 0
    with mp.get_context("fork").Pool(16) as pool:
        for i, (h, g, d, j) in enumerate(pool.imap(loadpair, Q, chunksize=5)):
            n = len(j)
            Q[i].update(offset=start)
            sl = slice(start, start + n)
            hh[:, sl] = h.T
            ng[sl] = g
            ix[sl] = j
            uidx[sl] = i
            codes, uni = pd.factorize(d)
            look = np.array([donors.setdefault(str(w), len(donors)) for w in uni], dtype="i4")
            ids[sl] = look[codes]
            start += n
    assert start == N
    print(time.ctime(), "loaded", N, flush=True)
    canon = np.arange(N, dtype="i4")
    stage = np.zeros(N, "i1")
    for t, threshold in enumerate([0, 175, 600]):
        z = np.flatnonzero((stage == 0) & (ng >= threshold)).astype("i4")
        s = z[np.argsort(hh[t, z], kind="stable")]
        v = hh[t, s]
        match = np.r_[False, v[1:] == v[:-1]]
        ii = np.flatnonzero(match)
        if len(ii):
            a = s[ii]
            b = s[np.maximum.accumulate(np.where(~match, np.arange(len(s)), 0))[ii]]
            canon[a] = b
            stage[a] = t + 1
        print("matched", t, len(ii), time.ctime(), flush=True)
        del s, v, match, ii
    for i in range(3):
        canon = canon[canon]
    assert (canon <= np.arange(N)).all()
    dup = np.flatnonzero(stage)
    win = canon[dup]
    np.savez(
        "core/duplicate_rows.npz",
        unit=uidx[dup],
        row=ix[dup],
        retained_unit=uidx[win],
        retained_row=ix[win],
        stage=stage[dup],
    )
    a = np.column_stack((uidx[dup], uidx[win], stage[dup]))
    df = pd.DataFrame(a, columns=["source", "retained", "rule"])
    counts = df.groupby(["source", "retained", "rule"]).size().reset_index(name="n")
    keys = [c["unit"] for c in Q]
    for z in ["source", "retained"]:
        counts[z] = np.array(keys)[counts[z]]
    counts.to_csv("meta/duplicates.tsv", sep="\t", index=False)
    labels = np.array(list(donors))
    D = pd.DataFrame(dict(a=ids[dup], b=ids[win]))
    D = D.loc[(D.a > 0) & (D.b > 0) & (D.a != D.b)]
    gr = D.groupby(["a", "b"]).size().reset_index(name="n").sort_values("n", ascending=False)
    parent = np.arange(len(labels))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    gr["link"] = (
        (gr.n >= 30)
        & (gr.n >= 0.95 * gr.groupby("a").n.transform("sum"))
        & (gr.n >= 0.95 * gr.groupby("b").n.transform("sum"))
    )
    for a, b in gr.loc[gr.link, ["a", "b"]].values:
        a1, b1 = find(a), find(b)
        parent[max(a1, b1)] = min(a1, b1)
    gr.a = labels[gr.a.values]
    gr.b = labels[gr.b.values]
    gr.to_csv("meta/donor_overlap.tsv", sep="\t", index=False)
    roots = np.array([find(i) for i in range(len(labels))])
    pd.DataFrame(dict(donor=labels[1:], linked_id=labels[roots[1:]])).to_csv(
        "meta/donors.tsv", sep="\t", index=False
    )
    print(
        "donors",
        len(labels) - 1,
        len(set(roots)) - 1,
        "rows with donor",
        np.sum((stage == 0) & (ids > 0)),
        flush=True,
    )
    for i, c in enumerate(Q):
        sl = slice(c["offset"], c["offset"] + c["nqc"])
        j = ix[sl][stage[sl] == 0]
        np.save(cache(c["unit"]) / "keep", j)
        c["retained"] = len(j)
    save("core/index.tsv", Q)
    print("retained", sum(c["retained"] for c in Q), "ready")


if __name__ == "__main__":
    match(catalog())
