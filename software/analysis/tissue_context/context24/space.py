from models import *
import sys

sys.path.insert(0, str(W / "spatial23"))
from segments import sources
from scipy.spatial import cKDTree


def evaluate():
    d = []
    detail = []
    inputs = []
    kid = pd.read_pickle(Q / "kid.pkl")
    for index, (organ, unit, dx, f, l, xy, c, depth, x) in enumerate(sources()):
        if dx in ["HC", "Ctrl"]:
            continue
        z = pd.read_pickle(Q / ("cos_" + unit + ".pkl")) if organ == "Colon" else kid.iloc[x.index]
        assert len(x) == len(z) and np.array_equal(x.CXCL10, z.CXCL10)
        n = len(c)
        near = np.zeros((n, 60), np.int32)
        rel = np.zeros(n)
        for fid in np.unique(f):
            ix = np.flatnonzero(f == fid)
            if len(ix) <= 60:
                continue
            dist, ii = cKDTree(xy[ix]).query(xy[ix], k=61)
            mask = ii != np.arange(len(ix))[:, None]
            mask[:, 60] = ~mask[:, :60].all(1)
            near[ix] = ix[ii[mask].reshape(-1, 60)]
            rad = dist[mask].reshape(-1, 60)[:, 23]
            rel[ix] = rad / np.median(rad)
        ok = (rel > 0) & (rel <= 1.5) & (depth > 0)

        def vec(k):
            return x[x.columns.intersection(k.split())].sum(1).to_numpy() > 0

        tests = {
            "C1Q Mac": (c == 1, vec("C1QA C1QB C1QC")),
            "Residency T": (c == 2, vec("CD69 ITGAE ITGA1 ZNF683 CXCR6")),
            "Inflam. Fib": (c == 3, vec("IL6 CXCL1 CCL2 MMP3 CXCL8 IL11")),
        }
        if organ == "Colon":
            tests["IgG plasma"] = (
                np.isin(l, ["PC IgG", "PC IgA", "PC IgA heat shock"]),
                l == "PC IgG",
            )
        else:
            tests["CCR6 T"] = (c == 2, z.CCR6.values > 0)
        hits = {
            "CCL20": z.CCL20.to_numpy() > 0,
            "CXCL9/10": vec("CXCL9 CXCL10"),
            "IFNG": z.IFNG.to_numpy() > 0,
        }
        for label, (parent, flag) in tests.items():
            ii = np.where(ok & parent)[0]
            q = flag[ii].astype(float)
            if min(q.sum(), len(ii) - q.sum()) < 20:
                continue
            N = near[ii]
            valid = ok[N]
            mask = (valid[:, :24].sum(1) >= 12) & (valid[:, 24:].sum(1) >= 18)
            ii = ii[mask]
            q = q[mask]
            N = N[mask]
            valid = valid[mask]
            if min(q.sum(), len(ii) - q.sum()) < 20:
                continue
            assert not np.any(N == ii[:, None])
            B = np.c_[
                np.ones(len(ii)),
                np.log(depth[ii]),
                np.log(rel[ii]),
                valid[:, :24].sum(1),
                valid[:, 24:].sum(1),
                pd.get_dummies(f[ii], drop_first=True, dtype=float).values,
            ]
            C = q - B @ np.linalg.lstsq(B, q, rcond=None)[0]
            if C @ C < 1e-6:
                continue
            if label == "IgG plasma":
                ann = pd.read_pickle(R / "regulatory_evidence/spatial/cosmx" / (unit + ".pkl"))
                ep = ann.subset.eq("epi").values
                refs = {"Main": C}
                for mode, cols in [
                    ("Local plasma and epithelium", [c == 0, ep]),
                    ("Cell fractions", [c == 0, ep, c == 1, c == 2, c == 3]),
                ]:
                    xx = [B]
                    for u in cols:
                        a0 = u[N] & valid
                        xx.extend(
                            [
                                a0[:, :24].sum(1) / valid[:, :24].sum(1),
                                a0[:, 24:].sum(1) / valid[:, 24:].sum(1),
                            ]
                        )
                    bb = np.column_stack(xx)
                    refs[mode] = q - bb @ np.linalg.lstsq(bb, q, rcond=None)[0]
            for signal, v in hits.items():
                if v[ok].sum() < 20:
                    continue
                end = valid & v[N]
                close = 100 * end[:, :24].sum(1) / valid[:, :24].sum(1)
                outer = 100 * end[:, 24:].sum(1) / valid[:, 24:].sum(1)
                a, b = (C @ close) / (C @ C), (C @ outer) / (C @ C)
                if label == "IgG plasma":
                    for name, H in refs.items():
                        detail.append([index, name, signal, (H @ (close - outer)) / (H @ H)])
                d.append([index, organ, dx, label, signal, int(q.sum()), len(q), a, b, a - b])
    extra = pd.DataFrame(detail, columns="id model signal gap".split())
    extra.to_pickle(Q / "conditional.pkl")
    rows = []
    for (mode, sig0), u in extra.groupby(["model", "signal"]):
        rows.append([mode, sig0, len(u), *twosided(u.gap)])
    print(
        save(
            pd.DataFrame(rows, columns="model signal units beta lo hi p".split()), "rings", []
        ).round(4)
    )
    t = pd.DataFrame(
        d, columns="idx organ dx partner signal positive centers near outer gap".split()
    )
    t.to_pickle(Q / "space.pkl")
    rows = []
    for (org, k, v), b in t.groupby(["organ", "partner", "signal"]):
        if len(b) < 5:
            continue
        for typ in ["near", "outer", "gap"]:
            if b[typ].std() == 0:
                continue
            rows.append(
                [
                    org,
                    k,
                    v,
                    typ,
                    len(b),
                    b.centers.sum(),
                    b.positive.sum(),
                    int(b[typ].gt(0).sum()),
                    *twosided(b[typ]),
                ]
            )
    h = save(
        pd.DataFrame(
            rows,
            columns="organ partner signal ring units centers positive higher beta lo hi p".split(),
        ),
        "space",
        ["ring"],
    )
    print(h[(h.ring == "gap") | (h.q < 0.05)].round(4).to_string(index=False))


if __name__ == "__main__":
    evaluate()
