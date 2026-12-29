from fit import *
from functools import lru_cache
from names.context import tissues
from scipy.special import softmax
from scipy.spatial.distance import cdist


def major_weights(X):
    # markers weighted by inverse prevalence, de-emphasize overlap
    f = np.bincount(X.indices, minlength=X.shape[1]) / X.shape[0]
    D = np.zeros((len(sid), len(L)), dtype="f")
    for i, a in enumerate(L[:-1]):
        for j, g in enumerate(MAJOR[a]):
            if g in sid:
                D[sid[g], i] = 1.15 if j < 7 else 0.8
    D /= np.maximum(1, np.sqrt((D > 0).sum(1, keepdims=True)))
    D *= np.clip(-np.log10(f[:, None] + 0.003), 0.65, 1.65)
    D /= np.maximum(3, np.sqrt((D**2).sum(0)))
    return D


@lru_cache(maxsize=2048)
def tissue_mask(t):
    return np.array([compatible(a, t) for a in L])


def score(X, markers, tis):
    z = X[:, markerix].copy()
    z.data = np.sqrt(np.minimum(z.data, 4.0))
    s = z @ markers[markerix]
    cnt = z.copy()
    cnt.data[:] = 1
    c = cnt @ (markers[markerix] > 0).astype("f")
    code, types = pd.factorize(tis)
    mask = np.array([tissue_mask(t) for t in types])[code]
    s[~mask] = 0
    s[c < 2] *= 0.36
    renal = np.array([("kidney" in tissues(t)) or ("uterus" in tissues(t)) for t in types])[code]
    mask[renal, mi["HSPC"]] = False
    s[renal, mi["HSPC"]] = 0
    G = [
        sid[g]
        for g in [
            "LRP2",
            "CUBN",
            "PKHD1",
            "SLC34A1",
            "UMOD",
            "SLC12A1",
            "SLC12A3",
            "AQP2",
            "PAX8",
            "ALDOB",
            "SLC5A2",
            "EPCAM",
            "KRT8",
            "KRT18",
        ]
        if g in sid
    ]
    if renal.any():
        z = X[renal][:, G]
        s[renal, mi["Epithelial"]] += np.minimum(3, np.diff(z.indptr) * 0.52)
    m = s.argmax(1)
    win = np.arange(len(s))
    s1 = s[win, m]
    c1 = c[win, m]
    s2 = np.partition(s, -2, axis=1)[:, -2]
    return m, c1, s1, s2, s, mask


def vote(ix, ds, labels, mask):
    w = np.exp(-2.5 * (ds - ds[:, :1]) / np.maximum(0.02, ds[:, -1:])).astype("f")
    a = np.zeros((len(ix), len(L)), dtype="f")
    np.add.at(a, (np.arange(len(a))[:, None], labels[ix]), w)
    a /= np.maximum(0.0001, a.sum(1, keepdims=True))
    a[~mask] = 0
    return a


def assign0(X, df, P):
    orig = pd.Categorical(df.origin, categories=L).codes.copy()
    orig[orig < 0] = len(L) - 1
    for r in read("names/conflicts.tsv"):
        orig[(df.project == r["project"]) & (df.label == r["label"])] = mi[r["proposed"]]
    wt = major_weights(X)
    M, C, A, B, S, mask = score(X, wt, df.tissue)
    i0 = np.arange(len(df))
    conf = (A > 1.18) & (C >= 4) & (A > 1.38 * B)
    valid = orig != mi["Other"]
    # hold out full study blocks when checking the expresssion classifier
    anchor = (valid & mask[i0, orig] & ~(conf & (orig != M) & (S[i0, orig] < 0.38 * A))) | conf
    train_label = np.where(conf & (~valid | (S[i0, orig] < 0.38 * A)), M, orig)
    W = unit(P)
    j = np.flatnonzero(anchor)
    f = index(W[j], 50)
    ids, ds = search(f, W, 22)
    nn.release(f)
    votes = vote(ids, ds, train_label[j], mask)
    v0 = votes.copy()
    # blind validation recomputed with entirely disjoint blocks
    blocks = np.array([int(tag(b)[:6], 16) % 5 for b in df.block])
    val = []
    for k in range(5):
        tr = np.flatnonzero(anchor & (blocks != k))
        te = np.flatnonzero(valid & (blocks == k))
        f = index(W[tr], 40)
        ids0, ds0 = search(f, W[te], 19)
        nn.release(f)
        yh = vote(ids0, ds0, train_label[tr], mask[te])
        z = np.argmax(yh, axis=1)
        val.append(
            pd.DataFrame(
                dict(
                    block=df.block.values[te],
                    mode=df["mode"].values[te],
                    origin=L[orig[te]],
                    predicted=L[z],
                    support=yh.max(1),
                )
            )
        )
    pd.concat(val).groupby(["block", "mode", "origin", "predicted"]).size().reset_index(
        name="n"
    ).to_csv("meta/block_validation.tsv", sep="\t", index=False)
    votes[i0, M] += np.minimum(0.75, 0.24 * A) * (A > 1.1 * B) * (C >= 3)
    votes[i0, M] += 0.75 * conf
    votes[i0, orig] += 0.95 * valid
    win = votes.argmax(1)
    win[votes.max(1) < 0.52] = mi["Other"]
    df["lineage"] = L[win]
    df["raw_support"] = v0.max(1)
    df["marker_lineage"] = L[M]
    df["marker_hits"] = C
    df["anchor"] = anchor
    df["predict"] = L[train_label]
    np.savez("models/broad.npz", wt=wt, j=j, labels=train_label[j])
    return df


def correct(P, df, groups):
    # hierarchical additive shrinkage, nested within lineage for the shared embedding
    r = P.copy()
    corr = []
    for typ, scale, strength in [("mode", 55, 0.65), ("block", 38, 0.58)]:
        delta = {}
        for a in np.unique(groups):
            ix = np.flatnonzero(groups == a)
            mu = r[ix].mean(0)
            for b, j in df.iloc[ix].groupby(typ).indices.items():
                sel = ix[j]
                d = (r[sel].mean(0) - mu) * strength * len(sel) / (len(sel) + scale)
                delta[(a, b)] = d
                r[sel] -= d
        corr.append(delta)
    return r, corr


def encode(P, df, groups, corr):
    r = P.copy()
    for typ, delta in zip(["mode", "block"], corr):
        for (a, b), j in (
            pd.DataFrame(dict(a=groups, b=df[typ].values))
            .groupby(["a", "b"], observed=True)
            .indices.items()
        ):
            if (a, b) in delta:
                r[j] -= delta[a, b]
    return r


def qc_metric(P, df, lineage):
    ix = np.random.default_rng(1).choice(len(P), min(len(P), 25000), replace=False)
    f = index(unit(P[ix]), 50)
    ids, d = search(f, unit(P[ix]), 16)
    nn.release(f)
    out = {}
    for attr in ["mode", "block", "lineage"]:
        lab = df[attr].values[ix]
        out[attr] = float(np.mean(lab[ids[:, 1:]] == lab[:, None]))
    return out


if __name__ == "__main__":
    if Path("core/final.tsv").stat().st_mtime > (base / "fit.pkl").stat().st_mtime:
        sample()
        model0()
    X = sp.load_npz(base / "fit.npz")
    df = pd.read_pickle(base / "fit.pkl")
    P = np.load(base / "pc0.npy")
    df = assign0(X, df, P)
    df.to_pickle(base / "assigned.pkl")
    print(time.ctime(), df.lineage.value_counts(), flush=True)
