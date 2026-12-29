from lib import *
from multiprocessing import get_context

f = P / "orthogonal"
f.mkdir(exist_ok=True)
t = selected()
t = eligible(t)
use = {
    "218acb_blood": ["T", "MonoMac"],
    "0e5c75_ileum": ["Epithelial"],
    "37a17b_cortex": ["Microglia", "Astrocyte", "Endothelial"],
    "9fcb0b_gingiva": ["Plasma", "B"],
    "a199ca_blood": ["T", "MonoMac"],
    "cdabcf_blood": ["T", "MonoMac"],
}
ixsid = np.load(prev / "sid.npy", mmap_mode="r")
us = np.searchsorted(units.stop.to_numpy(), ix, side="right")
idc = arr("source_index")
idx = np.where(ixsid >= 0)[0]
pops = arr("lineage")[idx]
a0 = ixsid[idx]
groups = {}
for p, ct in use.items():
    for cell in ct:
        r = t[(t.p == p) & (t.cluster == cell)]
        if len(r) < 5:
            continue
        nm = p + "__" + cell
        sub = idx[np.isin(a0, r.sid) & (pops == list(cat("lineage")).index(cell))]
        z = pd.DataFrame({"row": sub, "sid": ixsid[sub]})
        z = z.sample(frac=1, random_state=82).groupby("sid").head(40).sort_values("row")
        groups[nm] = z
        write(z, f / (nm + ".tsv"))


def matrix(q):
    u, j = q
    rec = units.iloc[u]
    M = read_csr(src / rec.matrix)
    m = np.load(src / "core/units" / rec.unit / "genes.npy")
    ii = np.where(m >= 0)[0]
    w = sp.csr_matrix((np.ones(len(ii), np.int32), (ii, m[ii])), shape=(M.shape[1], len(genes)))
    return M[idc[j]].astype(np.int32) @ w


def sample(nm):
    sub = groups[nm].row.values
    Y = sp.vstack([matrix((u, sub[us[sub] == u])) for u in np.unique(us[sub])], format="csr")
    Y.eliminate_zeros()
    Y.sort_indices()
    sp.save_npz(f / (nm + ".npz"), Y)
    print(nm, len(sub))


def qc(num):
    u, sid = num
    sub = np.where((ixsid == sid) & (us == u))[0]
    rng = np.random.default_rng(sid)
    if len(sub) > 4000:
        sub = np.sort(rng.choice(sub, 4000, replace=False))
    m = matrix((u, sub))
    m.eliminate_zeros()
    sp.save_npz(f / f"qc_{sid}.npz", m)
    np.save(f / f"qc_{sid}", sub)


if __name__ == "__main__":
    cand = (
        pd.DataFrame({"sid": a0, "u": us[idx]}).groupby(["sid", "u"]).size().reset_index(name="n")
    )
    v = df("foundation/samples.tsv")[["sid", "p", "dx", "modality"]].merge(cand)
    v = v[v.p.isin(use) & v.n.ge(1000)].sort_values("n", ascending=False).drop_duplicates("sid")
    Q = v.groupby(["p", "dx"]).head(2)
    write(Q, "orthogonal/qc_manifest.tsv")
    with get_context("fork").Pool(10) as pool:
        pool.map(sample, groups.keys())
        pool.map(qc, list(zip(Q.u, Q.sid)))
