"""Optional normalized cell-average sensitivity. This is distinct from raw UMI-based pseudobulk."""

from origin_linear import *


def readall(i):
    h = b / str(i)
    ptr = np.load(h / "ptr.npy")
    v = np.load(h / "value.npy", mmap_mode="r")
    nonempty = ptr[1:] > ptr[:-1]
    val = np.expm1(v.astype(float))
    total = np.zeros(len(gn))
    total[nonempty] = np.add.reduceat(val, ptr[:-1][nonempty])
    assert abs(val.sum() - total.sum()) < 1e-4
    return total


if __name__ == "__main__":
    ref = pd.read_pickle(W / "follow/private/gut.pkl")
    assert ref.index.equals(u[u.arm == "case"].index)
    with Pool(4) as pool:
        totals = pool.map(readall, ref.index)
    y = pd.DataFrame(totals, index=ref.index, columns=gn)
    check = pd.read_pickle(Q / "linear.pkl").groupby("unit").depth.sum().loc[ref.index]
    np.testing.assert_allclose(check, y.sum(1))
    keep = cv[ref.index].all(axis=0)
    assert (y.values[~cv[ref.index]] == 0).all()
    Y = np.log2(1 + 1e6 * y.loc[:, keep].div(y.sum(1), axis=0))
    print(Y.shape, check.shape, Y.index.equals(ref.index), len(Y.columns.intersection(tx.genes)))
    Y.to_pickle(Q / "gut_log2cpm.pkl")
