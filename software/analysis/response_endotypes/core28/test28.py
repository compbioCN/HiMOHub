from load28 import *
from scipy import stats as st
from itertools import product
import warnings

reps = 9999
g = np.random.default_rng(28006)


def compute(b, t, terms, ix):
    # Scale and average paired differences with baseline gene SD for each resample.
    y = []
    for group in ["Shared", "Epithelial", "Myeloid"]:
        genes = terms[group]
        sd = b[genes].values[ix].std(axis=1)
        sd[sd < 1e-7] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            y.append(np.nanmean((t[genes].values - b[genes].values)[ix] / sd[:, None, :], axis=2))
    x = np.stack(y, axis=-1)
    s = st.rankdata(x, axis=1)
    s -= s.mean(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = s / np.linalg.norm(s, axis=1, keepdims=True)
    u = (s[:, :, :1] * s[:, :, 1:]).sum(axis=1)
    return x, np.c_[u, u[:, 0] - u[:, 1]]


def cut(u):
    x = u[1:]
    x = x[np.isfinite(x)]
    return [
        u[0],
        *np.quantile(x, [0.025, 0.975]),
        min(1, 2 * (1 + min((x >= 0).sum(), (x <= 0).sum())) / (1 + len(x))),
        len(x),
    ]


def score(b, t):
    return [
        i
        for i in full
        if i in b and b[i].std(ddof=0) > 0.05 and b[i].notna().all() and t[i].notna().all()
    ]


def run():
    data = pd.read_pickle(P / "pairs.pkl")
    results = []
    features = []
    out = {}
    delta = {}
    for (k, site), (b, t, dx) in data.items():
        for subset in ["All", "PsA"] if k == "304063" else ["All"]:
            ii = dx.index if subset == "All" else dx[dx == "PsA"].index
            x = b.loc[ii]
            z = t.loc[ii]
            n = len(x)
            meas = score(x, z)
            draw = np.vstack([np.arange(n), g.integers(n, size=(reps, n))])
            for label, terms in [
                ("Full", panels),
                ("Shared genes", common),
                ("No other S100", panels),
            ]:
                a = {
                    j: [
                        i
                        for i in v
                        if i in meas
                        and not (label.startswith("No") and j != "Shared" and i.startswith("S100"))
                    ]
                    for j, v in terms.items()
                }
                for u in a:
                    features.append(
                        [
                            "GSE" + k,
                            site,
                            subset,
                            label,
                            u,
                            len(a[u]),
                            len(terms[u]),
                            "|".join(a[u]),
                        ]
                    )
                if len(a["Shared"]) != 2 or min(len(a[v]) for v in ["Epithelial", "Myeloid"]) < 5:
                    continue
                if label == "Shared genes" and a != terms:
                    continue
                xx, r = compute(x, z, a, draw)
                out[k, site, subset, label] = r
                delta[k, site, subset, label] = pd.DataFrame(
                    xx[0], index=ii, columns=["Shared", "Epithelial", "Myeloid"]
                )
                results.append(
                    [
                        "GSE" + k,
                        site,
                        subset,
                        label,
                        n,
                        len(a["Epithelial"]),
                        len(a["Myeloid"]),
                        r[0, 0],
                        r[0, 1],
                        *cut(r[:, 2]),
                    ]
                )
    d = pd.DataFrame(
        results,
        columns="study tissue subset panel people genes_epi genes_mye rho_epi rho_mye difference lo hi p_boot valid_draws".split(),
    )
    d["q_boot"] = st.false_discovery_control(d.p_boot)
    output(d, "coupling")
    output(
        pd.DataFrame(
            features, columns="study tissue subset panel role selected listed genes".split()
        ),
        "genes",
    )
    print(d.query('panel=="Full"').round(3).to_string(index=False))
    pd.to_pickle(delta, P / "change.pkl")
    pd.to_pickle(out, P / "bootstrap.pkl")
    comp = []
    for label in ["Full", "Shared genes", "No other S100"]:
        for name, skin, joint, cond in [
            ("Week 12", ["171012", "137218"], "304063", "All"),
            ("RNA-seq", ["171012"], "304063", "All"),
            ("Array vs RNA-seq", ["137218"], "304063", "All"),
            ("PsA subset", ["171012", "137218"], "304063", "PsA"),
            ("Infliximab", ["57376"], "57376", "All"),
        ]:
            try:
                aa = np.mean([out[s, "Skin", "All", label][:, 2] for s in skin], axis=0)
                bb = out[joint, "Synovium", cond, label][:, 2]
            except KeyError:
                continue
            comp.append([name, label, aa[0], bb[0], *cut(aa - bb)])
    c = pd.DataFrame(comp, columns="test panel skin synovium gap lo hi p_boot valid_draws".split())
    c["q_boot"] = float("nan")  # joint multiplicity correction in checks.py
    c = c.drop(columns="q_boot")
    print(c.round(4).to_string(index=False))
    output(c, "test")


if __name__ == "__main__":
    run()
