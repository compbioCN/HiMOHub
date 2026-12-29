"""Build sender × receiver contact matrices for the same LIANA interactions."""

from fit30 import *
import subprocess


def compile_engine():
    src = (H / "sparse30.cpp").read_text()
    src = src.replace("double* results){", "double* results,const int* code,int c,double* signal){")
    src = src[: src.index("    for (int j=0;j<g;j++){")] + src[src.index("    // LIANA") :]
    src = src.replace(
        "ng+=m;link+=m>0;",
        """ng+=m;link+=m>0;
                int x=code[i],y=code[ind[v]];
                if(x>=0&&y>=0&&m>0)signal[(p*c+x)*c+y]+=a[i]*m/S;""",
    )
    subprocess.run(
        [
            "g++",
            "-x",
            "c++",
            "-std=c++17",
            "-O3",
            "-shared",
            "-fPIC",
            "-o",
            str(H / "network30.so"),
            "-",
        ],
        input=src.encode(),
        check=True,
    )


def build(p):
    dst = p / "network.npz"
    if dst.exists():
        return
    eng = ct.CDLL(str(H / "network30.so")).analyze
    eng.restype = None
    eng.argtypes = engine.argtypes + [ct.c_void_p, ct.c_int, ct.c_void_p]
    c = json.loads((p / "association.json").read_text())
    name = c["atlas"]["names"]
    a = np.load(p / "weights.npy")
    code = np.argmax(a, axis=1).astype("i4")
    code[a.sum(1) == 0] = -1
    g = np.load(p / "genes.npy")
    idx = {s.upper(): i for i, s in enumerate(g)}
    lr = json.loads((p / "lr.json").read_text())
    mat, ind, NN = [np.load(p / (f + ".npy"), mmap_mode="r") for f in ["data", "ind", "ptr"]]
    f = np.diff(NN)
    G = sp.load_npz(p / "graph.npz")
    vec = []
    for l, r, *args in lr:
        subs = [sorted([idx[x] for x in s.split("_")], key=lambda j: f[j]) for s in (l, r)]
        vec.append(sum([v + [-1] * (10 - len(v)) for v in subs], []))
    vec = np.array(vec, "i4")
    depth = np.load(p / "map.npz")["depth"].astype("d")
    sig = np.zeros((len(lr), len(name), len(name)), "d")
    res = np.zeros((len(lr), 6), "d")
    dummy = np.empty(1, "d")
    eng(
        len(depth),
        len(g),
        *[ptr(x) for x in [mat, ind, NN, G.indptr, G.indices, depth, dummy]],
        len(lr),
        ptr(vec),
        ptr(res),
        ptr(code),
        len(name),
        ptr(sig),
    )
    np.testing.assert_allclose(res[:, 3], [r[5] for r in lr])
    assert (sig.sum((1, 2)) <= res[:, 3] + 1e-7).all()
    tmp = p / "mapped.npz"
    np.savez_compressed(tmp, vals=sig.astype("f"), names=np.array(name))
    tmp.replace(dst)
    print(p.name, len(lr), flush=True)


if __name__ == "__main__":
    compile_engine()
    with mp.get_context("fork").Pool(6) as pool:
        pool.map(build, sorted(p.parent for p in (H / "data").glob("*/result.json")), chunksize=1)
