from units import *
from names.ontology import MAJOR, LABEL
from names.context import compatible
from scipy.linalg import eigh
from scipy.stats import rankdata
from scipy.sparse import csr_matrix
import subprocess

nn = ct.CDLL("scripts/nn.so")
nn.build.restype = ct.c_void_p


def index(X, ef=27):
    X = np.ascontiguousarray(X, "f")
    return ct.c_void_p(nn.build(*X.shape, addr(X), ef))


def search(model, X, k=13):
    X = np.ascontiguousarray(X, "f")
    ids = np.empty((len(X), k), "i4")
    dist = np.empty_like(ids, "f")
    if len(X):
        nn.query(model, *X.shape, k, addr(X), addr(ids), addr(dist))
    return ids, dist


def unit(x):
    return (x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-8)).astype("f")


L = np.asarray(list(MAJOR) + ["Other"])
mi = {s: i for i, s in enumerate(L)}
MG = {j for v in MAJOR.values() for j in v}
markerix = np.array(sorted(sid[j] for j in MG if j in sid))
panels = defaultdict(set)
for p in read("names/panels.tsv"):
    panels[p["lineage"]].update(p["genes"].split("|"))
base = Path("models")
base.mkdir(exist_ok=True)


def active():
    return [v for v in read("core/final.tsv") if int(v["final"]) > 0]


def sample1(x):
    c, n = x
    u = c["unit"]
    r = cache(u)
    ke = np.load(r / "final.npy")
    a = np.load(r / "sample.npy")
    j = np.flatnonzero(np.isin(a, ke, assume_unique=True))
    if len(j) == 0:
        return
    y = pd.read_pickle(r / "obs.pkl").iloc[a[j]]
    seed = np.random.default_rng(int(u[:8], 16))
    w = np.ones(len(y))
    for h in ["origin", "donor", "mode", "arm"]:
        cnt = y[h].value_counts()
        w *= np.maximum(1, cnt.reindex(y[h]).to_numpy()).astype("f") ** (-0.23)
    sel = np.sort(seed.choice(len(j), min(n, len(j)), replace=False, p=w / w.sum()))
    y = y.iloc[sel].copy()
    y["mode"] = y["mode"].astype(object).replace("unknown", c["mode_fix"] or "unknown")
    y["pos"] = a[j[sel]]
    y["unit"] = u
    y["project"] = c["project"]
    y["block"] = c["block"]
    yy = y[
        ["unit", "pos", "origin", "tissue", "mode", "arm", "donor", "project", "block", "label"]
    ].astype(object)
    return sp.load_npz(r / "sample.npz")[j[sel]], yy


def sample():
    Q = active()
    sz = Counter()
    for x in Q:
        sz[x["block"]] += int(x["final"])
    goal = {b: min(4500, round(2.7 * np.sqrt(n) + 130)) for b, n in sz.items()}
    args = [(x, max(2, round(goal[x["block"]] * int(x["final"]) / sz[x["block"]]))) for x in Q]
    print("goal", sum(y for x, y in args), time.ctime())
    with mp.get_context("fork").Pool(18) as t:
        s = [z for z in t.imap(sample1, args, chunksize=5) if z is not None]
    X = sp.vstack([x[0] for x in s], format="csr")
    y = pd.concat([x[1] for x in s], ignore_index=True)
    y.pos = y.pos.astype("i4")
    # bound study contributions, with deterministic rare-phenotype sampling
    if len(y) > 192000:
        j = np.sort(np.random.default_rng(553).choice(len(y), 192000, replace=False))
        X = X[j]
        y = y.iloc[j].reset_index(drop=True)
    y.to_pickle(base / "fit.pkl")
    sp.save_npz(base / "fit.npz", X, compressed=False)
    print("training", X.shape, X.nnz, y.origin.value_counts().head(12), time.ctime())


def hvg(X, batch, m, markers=()):
    # within-block binned variance ranks, weighted equally across studies
    avail = np.array(
        [
            not re.search(
                r"^(?:MT-|RP[LS][0-9P]|MALAT1$|NEAT1$|[XY]IST$|[RT]S4Y|DDX3Y$|KDM5D$|EIF1AY$|UTY$|RPS4Y|IG[HKL][VJD]|TR[ABDG][VJ]|AC[0-9]|AL[0-9]|ENSG)",
                s,
            )
            for s in symbols
        ]
    )

    def one(x):
        count = np.bincount(x.indices, minlength=x.shape[1])
        mean = np.bincount(x.indices, x.data, minlength=x.shape[1]) / x.shape[0]
        v = np.bincount(x.indices, x.data**2, minlength=x.shape[1]) / x.shape[0] - mean**2
        ok = np.flatnonzero((count >= max(5, x.shape[0] * 0.002)) & avail & (v > 1e-5))
        w = np.zeros(x.shape[1])
        for b in np.array_split(ok[np.argsort(mean[ok])], 20):
            if len(b):
                w[b] = np.maximum(0, rankdata(v[b] / (mean[b] + 0.005)) / len(b) - 0.65)
        return w

    score = one(X)
    n = 0
    w = np.zeros_like(score)
    for j in pd.Series(batch).groupby(batch).indices.values():
        if len(j) >= 60:
            w += one(X[j])
            n += 1
    score += 3 * w / max(n, 1)
    keep = set(np.argsort(-score)[: min(m, int(np.sum(score > 0)))])
    keep.update(sid[a] for a in markers if a in sid)
    return np.array(sorted(keep))


def mat(X, mod):
    x = X[:, mod["hv"]].tocsr()
    x.data = np.minimum(x.data * mod["sd"][x.indices], 10.0)
    return x


def pca(X, batch, m, rank, markers):
    hv = hvg(X, batch, m, markers)
    x = X[:, hv]
    v = np.asarray(x.power(2).mean(0)).ravel() - np.asarray(x.mean(0)).ravel() ** 2
    d = np.maximum(0.12, np.sqrt(np.maximum(v, 0)))
    mod = dict(hv=hv, sd=(1 / d).astype("f"))
    x = mat(X, mod)
    mu = np.asarray(x.mean(0)).ravel()
    k = min(rank, len(hv) - 1, len(batch) - 1)
    r = min(k + 16, len(hv), len(batch))
    V = np.random.default_rng(309).normal(size=(len(hv), r)).astype("f")

    def cov(v):
        return x.T @ (x @ v) - np.outer(mu, x.shape[0] * (mu @ v))

    for i in range(5):
        V = np.linalg.qr(cov(V), mode="reduced")[0]
    eig, rot = np.linalg.eigh(V.T @ cov(V))
    proj = (V @ rot[:, ::-1][:, :k]).copy()
    mod.update(proj=proj, cent=mu @ proj, eig=eig[::-1][:k])
    return mod, x @ proj - mod["cent"]


def pcs(X, mod):
    return mat(X, mod) @ mod["proj"] - mod["cent"]


def model0():
    X = sp.load_npz(base / "fit.npz")
    df = pd.read_pickle(base / "fit.pkl")
    mod, P = pca(X, df.block.values, 2400, 42, MG)
    np.savez(base / "global.npz", **mod)
    np.save(base / "pc0", P)
    print("PCA", P.shape, time.ctime())


if __name__ == "__main__":
    sample()
    model0()
