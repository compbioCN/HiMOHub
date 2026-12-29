from base31 import *
from tracks31 import chrname
import ctypes

lib = ctypes.CDLL(str(P / "region.so"))
d = P / "reg"
d.mkdir(exist_ok=True)


def work(t):
    i, p, f = t
    a = d / (f + ".npy")
    if a.exists():
        return
    x = np.zeros(62400)
    n = np.zeros(len(x), "i")
    assert (
        lib.avg(p.encode(), i, ctypes.c_void_p(x.ctypes.data), ctypes.c_void_p(n.ctypes.data)) > 0
    )
    x[n == 0] = np.nan
    np.save(a, x / n.clip(min=1))


def jobs(i):
    return [r for r in files(i) if r.name.startswith("GSM") and r.name.endswith(".gz")]


if __name__ == "__main__":
    with get_context("fork").Pool(10) as pool:
        for i in [1917, 1943, 1854, 1935, 1894]:
            u = jobs(i)
            pool.map(work, [(i, r.path, r.file_id) for r in u], chunksize=1)
            y = np.stack([np.load(d / (r.file_id + ".npy")) for r in u], 1)
            js = np.flatnonzero(np.isfinite(y).any(1))
            names = [
                "%s:%s-%s" % (chrname(j // 2600 + 1), (j % 2600) * 100000, (j % 2600 + 1) * 100000)
                for j in js
            ]
            s = (
                "Depth at PASS CpGs"
                if i == 1854
                else "Source track values"
                if i in [1943, 1935]
                else "Reported site values"
            )
            save(
                i,
                "window",
                y[js],
                names,
                "100 kb windows · deposited coordinates",
                s,
                "tracks",
                "GEO",
                labs=[r.name.split("_")[0] for r in u],
                notes="Unweighted mean over listed positions per 100 kb interval, autosomes and sex chromosomes. Missing bins are omitted. Depth and track signals are not methylation fractions.",
            )
