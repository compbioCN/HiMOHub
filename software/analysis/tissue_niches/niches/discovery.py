from matrix import *
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from scipy.spatial.distance import cdist


def xfer(M, B):
    return cdist(np.sqrt(B / 24.0), M).argmin(1)


def data():
    y = np.load(T / "pilot.npz") if (T / "pilot.npz").exists() else None
    if y:
        return y["x"], y["i"]
    X = []
    I = []
    for i, cell in enumerate(cells()):
        if cell["organ"] != "Colon":
            break
        B = cell["B"]
        X.append(B[np.random.default_rng(2021 + i).choice(len(B), 9000, replace=False)])
        I.append(np.repeat(i, len(X[-1])))
    X = np.vstack(X)
    I = np.concatenate(I)
    np.savez(T / "pilot.npz", x=X, i=I)
    return X, I


def kmeans(B, k, n=15):
    m = KMeans(k, random_state=52, n_init=n).fit(np.sqrt(B / 24))
    return m.cluster_centers_, m.labels_, m.inertia_


if __name__ == "__main__":
    X, I = data()
    for k in range(3, 10):
        M, y, h = kmeans(X, k, 18)
        np.save(T / f"K{k}.npy", M)
        print(k, round(h / len(y), 4))
        print(
            pd.DataFrame(X / 24, columns="Other M T E F".split()).groupby(y).mean().round(3),
            flush=True,
        )
