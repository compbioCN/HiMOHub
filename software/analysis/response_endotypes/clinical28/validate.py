from model import *
from sklearn.metrics import roc_auc_score, roc_curve


def auc(y, xy):
    z = np.asarray(xy)
    a = z[y]
    b = z[~y]
    h = (np.sign(a[:, None, :] - b[None, :, :]) + 1) * 0.5
    v = h.mean(axis=(0, 1))
    S = np.cov(h.mean(axis=1).T) / len(a) + np.cov(h.mean(axis=0).T) / len(b)
    np.testing.assert_allclose(v, [roc_auc_score(y, x) for x in z.T])
    return v, S


def evaluate():
    coefs = pd.read_pickle(P / "models.pkl")
    rows = []
    gain = []
    roc = []
    grades = []
    within = []
    groups = []
    res = []
    labels = ["Blood", "CRP", "Calprotectin"]
    for ver, (scores, _, _) in coefs.items():
        raw = scores[scores.nancy.notna()].copy()
        assert len(raw) == 1183 and raw.pid.nunique() == 543 and raw.ghas_sum7.notna().all()
        assert raw.nancy.between(0, 4).all()
        p = raw.groupby("pid")[
            names + labels + ["nancy", "ghas_sum7", "endoremiss", "max_nancy", "dx", "Mayo"]
        ].max()
        p["sites"] = raw.groupby("pid").size()
        p["active"] = p.nancy.ge(2)
        p["remission"] = p.endoremiss.eq(1)
        assert p.endoremiss.notna().all()
        assert p.max_nancy.ge(p.nancy).all()
        print("Official vs observed max mismatches", p.nancy.ne(p.max_nancy).sum())
        tab = {}
        for scope, t in [
            ("All", p),
            ("Remission", p[p.remission]),
            ("UC", p[p.dx.eq("UC")]),
            ("CD", p[p.dx.eq("CD")]),
            ("UC remission", p[p.remission & p.dx.eq("UC")]),
            ("CD remission", p[p.remission & p.dx.eq("CD")]),
        ]:
            tb = [("Primary" if scope in ["All", "Remission"] else "By diagnosis", t, names)]
            if scope in ["All", "Remission"] and ver == "Full":
                tb += [("Matched " + j, t.dropna(subset=[j]), ["Marker", j]) for j in labels]
                tb += [("Registry maximum", t.assign(active=t.max_nancy.ge(2)), names)]
                tb += [("Variable count", t[t.sites > 1], names)]
            for family, dd, lab in tb:
                y = dd.active.to_numpy()
                if min(y.sum(), (~y).sum()) < 4:
                    continue
                v, S = auc(y, dd[lab])
                i0 = [ver, family, scope, len(dd), y.sum()]
                for i, k in enumerate(lab):
                    ci = stats.norm.ppf(0.975) * np.sqrt(S[i, i])
                    rows.append([*i0, k, v[i], max(v[i] - ci, 0), min(v[i] + ci, 1)])
                    fr, tr, th = roc_curve(y, dd[k])
                    if family == "Primary" or family == "Matched Blood":
                        roc += [[ver, family, scope, k, x, r] for x, r in zip(fr, tr)]
                    for j in range(i):
                        b = v[i] - v[j]
                        if family.startswith("Matched "):
                            b = -b
                            compare = [lab[j], k]
                        else:
                            compare = [k, lab[j]]
                        se = np.sqrt(S[i, i] + S[j, j] - 2 * S[i, j])
                        ci = stats.norm.ppf(0.975) * se
                        gain.append(
                            [*i0, *compare, b, b - ci, b + ci, 2 * stats.norm.sf(abs(b / se))]
                        )
            if ver == "Full":
                for metric in ["ghas_sum7", "nancy"]:
                    for k in names + labels:
                        uu = t[[k, metric]].dropna()
                        r, pv = stats.spearmanr(uu[k], uu[metric])
                        grades.append([scope, len(uu), metric, k, r, pv])
                if scope in ("All", "Remission"):
                    for j, u in t.groupby("nancy"):
                        groups.append(
                            [
                                scope,
                                j,
                                len(u),
                                u.Blood.notna().sum(),
                                u.CRP.notna().sum(),
                                u.Calprotectin.notna().sum(),
                            ]
                        )
        vals = []
        for pid0, u in raw.groupby("pid"):
            if len(u) == 1 or not u.nancy.ge(2).any() or not u.nancy.lt(2).any():
                continue
            a = u.loc[u.nancy.ge(2), names].values
            b = u.loc[u.nancy.lt(2), names].values
            vals.append(
                [
                    pid0,
                    u.dx.iloc[0],
                    u.endoremiss.iloc[0],
                    u.ileal.nunique() == 1,
                    *((np.sign(a[:, None, :] - b[None, :, :]) + 1) * 0.5).mean(axis=(0, 1)),
                ]
            )
        pa = pd.DataFrame(vals, columns=["pid", "dx", "remit", "same"] + names)
        for sc, w in [
            ("All", pa),
            ("Remission", pa[pa.remit == 1]),
            ("UC", pa[pa.dx == "UC"]),
            ("CD", pa[pa.dx == "CD"]),
            ("Same compartment", pa[pa.same]),
        ]:
            if len(w) < 4:
                continue
            for lab in names:
                r = w[lab].to_numpy()
                lo, hi = stats.t.interval(0.95, len(w) - 1, loc=r.mean(), scale=stats.sem(r))
                pv = stats.ttest_1samp(r, 0.5).pvalue
                within.append([ver, sc, len(w), lab, r.mean(), max(lo, 0), min(hi, 1), pv])
        res.append((p, pa))
    pd.to_pickle(res, P / "patients.pkl")
    names0 = "version family scope people active "
    save(pd.DataFrame(rows, columns=(names0 + "model auc lo hi").split()), "auc")
    g = pd.DataFrame(gain, columns=(names0 + "model comparator gain lo hi p").split())
    g["group"] = np.where(g.family.str.startswith("Matched"), "Blood", g.family)
    g["q"] = g.groupby(["version", "group"]).p.transform(stats.false_discovery_control)
    save(g, "gain")
    print(g[g.version == "Full"].round(4).to_string(index=False))
    save(pd.DataFrame(roc, columns="version family scope model fpr tpr".split()), "roc")
    gra = pd.DataFrame(grades, columns="scope people histology marker rho pvalue".split())
    gra["q"] = stats.false_discovery_control(gra.pvalue)
    save(gra, "grade")
    save(pd.DataFrame(groups, columns="scope nancy people blood crp fecal".split()), "distribution")
    ww = pd.DataFrame(within, columns="version scope people model concordance lo hi p".split())
    ww["q"] = ww.groupby("version").p.transform(stats.false_discovery_control)
    print(ww.query('version=="Full"').round(4).to_string(index=False))
    save(ww, "local")


if __name__ == "__main__":
    evaluate()
