from source import *
import numpy as np, pandas as pd, scipy.sparse as sp, ctypes as ct, re, traceback, multiprocessing as mp

sys.path.insert(0, str(root))
from names.ontology import major

lib = ct.CDLL("scripts/measure.so")


def addr(a):
    return ct.c_void_p(a.ctypes.data)


genes = list(read("core/genes.tsv"))
symbols = np.array([j["gene"] for j in genes])
sid = {v: i for i, v in enumerate(symbols)}
common = {j["gene"] for j in genes if j["common"] == "1"}
ens = {x["id"]: x["gene"] for x in read("core/ensembl.tsv")}


def name(s):
    if s.startswith("ENSG"):
        return ens.get(s.split(".")[0], s.split(".")[0])
    return s.strip()


def units():
    return {
        tag(str(d.parent)): d.parent
        for w in ["incoming", "rescue", "technical"]
        for d in sorted(Path(w, "units").glob("*/READY"))
    }


def cache(u):
    return Path("core/units") / u


def loadx(d):
    X = sp.load_npz(d / "X.npz").tocsr()
    return X


def norm(X, mode, q=None):
    X.data = X.data.astype("f", copy=False)
    p = X.indptr.astype("i8", copy=False)
    if q is None:
        q = np.zeros((X.shape[0], 4))
        if mode == 1:
            X.data = np.expm1(X.data)
            mode = 2
        q[:, 0] = np.ravel(X.sum(1))
    lib.norm(X.shape[0], addr(p), addr(X.data), addr(q), mode)
    return X


def mapping(d):
    return np.array([sid.get(name(k["gene"]), -1) for k in read(d / "genes.tsv")], dtype="i4")


def limit(X, cols, n):
    # place indexed sparse columns into a shared feature space
    C = sp.csr_matrix(
        (np.ones(sum(cols >= 0), dtype="f"), (np.where(cols >= 0)[0], cols[cols >= 0])),
        shape=(len(cols), n),
    )
    M = X @ C
    M.sort_indices()
    return M


def prepare(pair):
    u, d = pair
    r = cache(u)
    try:
        r.mkdir(exist_ok=True, parents=True)
        c = json.loads((d / "meta.json").read_text())
        p = c["project"]
        b = projects[p]["block"]
        mode = {"counts": 0, "lognorm": 1, "normalized": 2}[c["scale"]]
        g = [name(k["gene"]) for k in read(d / "genes.tsv")]
        cols = np.array([sid.get(s, -1) for s in g], dtype="i4")
        if len(set(cols)) < 1500:
            raise ValueError("insufficient mapped genes " + str(len(set(cols))) + str(g[:2]))
        np.save(r / "genes", cols)
        obs = pd.read_csv(d / "obs.tsv.gz", sep="\t", keep_default_na=False, dtype=str)
        n = len(obs)
        obs["row"] = obs.row.astype("i8")
        obs["mode"] = obs["mode"].replace("", c["mode"])
        for field in ["tissue", "label", "donor", "arm", "diagnosis", "disease"]:
            if field not in obs:
                obs[field] = ""
            obs[field] = obs[field].astype("category")
        if "barcode" in obs:
            obs.drop(columns="barcode", inplace=True)
        obs["mode"] = obs["mode"].astype("category")
        obs["origin"] = obs.label.map(major).astype("category")
        X = loadx(d)
        assert X.shape == (n, len(g)), (X.shape, n, len(g))
        X.eliminate_zeros()
        if not np.isfinite(X.data).all() or X.data.min(initial=0) < 0:
            raise ValueError("invalid values")
        if mode == 1 and X.data.max(initial=0) > 32:
            raise ValueError("unknown log scale")
        if (
            mode == 0
            and X.data.dtype.kind == "f"
            and np.max(np.abs(X.data[:200000] - np.round(X.data[:200000])), initial=0) > 1e-3
        ):
            raise ValueError("noncount")
        key = np.array([int(tag(s)[:16], 16) for s in g], "u8")
        flags = np.array(
            [
                int(s.upper().startswith("MT-"))
                + 2 * (s in common)
                + 4 * (s in common and int(k) % 3 == 0)
                for s, k in zip(g, key)
            ],
            "i4",
        )
        hasmt = (flags & 1).sum() > 1
        ptr = X.indptr.astype("i8", copy=False)
        idx = X.indices.astype("i4", copy=False)
        X.data = X.data.astype("f", copy=False)
        ha = np.empty((n, 3), "u8")
        q = np.empty((n, 4))
        lib.measure(n, *map(addr, [ptr, idx, X.data, key, flags, ha, q]), mode)
        if (q[:, 0] <= 0).all():
            raise ValueError("no positive cells")
        good = (
            (q[:, 1] >= 200)
            & (q[:, 3] >= 100)
            & (q[:, 2] <= np.where(obs["mode"] == "nucleus", 0.05, 0.20))
            & (q[:, 0] >= (500 if mode == 0 else 1))
        )
        for field, arr in zip(["total", "ng", "mt", "ncommon"], q.T):
            obs[field] = arr.astype("i4" if field in ["ng", "ncommon"] else "f")
        obs["qc"] = good
        obs.to_pickle(r / "obs.pkl")
        np.save(r / "hash", ha)
        rng = np.random.default_rng(int(u[:8], 16))
        sel = np.flatnonzero(good)
        # candidate reference supplemented with scarce submitted phenotypes
        j = np.sort(
            rng.choice(
                sel,
                min(len(sel), int(1 + len(sel) * 0.030 + np.sqrt(len(sel)) * 0.65)),
                replace=False,
            )
        )
        xx = norm(X[j], mode, np.ascontiguousarray(q[j]))
        xx = limit(xx, cols, len(sid))
        sp.save_npz(r / "sample.npz", xx, compressed=False)
        np.save(r / "sample", j)
        v = dict(
            unit=u,
            path=str(d),
            project=p,
            block=b,
            file_id=c["file_id"],
            scale=mode,
            n=n,
            nqc=int(good.sum()),
            sample=len(j),
            features=len(g),
            mapped=len(set(cols) - {-1}),
            has_mt=bool(hasmt),
            low_complexity=int(((q[:, 1] < 200) | (q[:, 3] < 100)).sum()),
            high_mt=int((q[:, 2] > np.where(obs["mode"] == "nucleus", 0.05, 0.20)).sum()),
            low_umi=int((q[:, 0] < 500).sum() if mode == 0 else 0),
            labels=int((obs.origin != "Other").sum()),
            donors=int((obs.donor != "").sum()),
        )
        (r / "qc.json").write_text(json.dumps(v))
        return 1
    except Exception:
        print(d, traceback.format_exc(), flush=True)
        (r / "error").write_text(traceback.format_exc())
        return 0


if __name__ == "__main__":
    seen = set()
    npool = 22
    wait = {}
    last = 0
    with mp.get_context("fork").Pool(npool, maxtasksperchild=80) as t:
        while True:
            z = units()
            for u, d in z.items():
                if u in seen:
                    continue
                seen.add(u)
                if not (cache(u) / "qc.json").exists():
                    wait[u] = t.apply_async(prepare, ((u, d),))
            for u, a in list(wait.items()):
                if a.ready():
                    a.get()
                    del wait[u]
            if len(seen) - len(wait) != last:
                last = len(seen) - len(wait)
                print(time.ctime(), last, "of", len(seen), flush=True)
            if Path("logs/stop.qc").exists() and not wait:
                break
            time.sleep(4)
