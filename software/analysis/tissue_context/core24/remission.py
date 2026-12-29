"""Separate clinical response, endoscopy, histology and local change."""

from link import *

obs, d = pd.read_pickle(Q / "link.pkl")
scope = {
    "Local": d.history.eq("IN"),
    "Remission": d.history.eq("IN") & d.R.eq(1),
    "Histology": d.history.eq("IN") & d.Hist.eq(1),
    "Combined": d.history.eq("IN") & d.Both.eq(1),
    "Persistent": d.history.eq("II"),
    "Quiet": d.history.eq("NN"),
}


def test(x):
    t = stats.ttest_1samp(x, 0)
    return x.mean(), *t.confidence_interval(), t.pvalue


def compare(a, b, idx, keep, key, program, mm):
    for group, mask in mm.items():
        j = d.index[mask].intersection(idx)
        z = pd.DataFrame({"initial": a.loc[j], "final": b.loc[j], "donor": d.loc[j].donor}).dropna()
        u = z.groupby("donor").mean()
        if len(u) < 6 or (u.final - u.initial).std() < 1.0e-10:
            continue
        keep.append(
            [
                group,
                key,
                program,
                len(z),
                len(u),
                u.initial.mean(),
                u.final.mean(),
                *test(u.final - u.initial),
            ]
        )


def pc(names, h):
    return pd.DataFrame(
        names, columns=("scope group term segments people start end beta lo hi p".split())
    )


def getpair(y):
    return tuple(y.loc[d[k]].set_axis(d.index) for k in ["key", "key_end"])


def clinical():
    rows = []
    for dx in ["All", "CD", "UC"]:
        e = d if dx == "All" else d[d.diagnosis.eq(dx)]
        for k, v in [
            ("Remission", "R"),
            ("Histology", "Hist"),
            ("Endoscopy", "Endo"),
            ("Combined", "Both"),
        ]:
            for hist, a in e.groupby("history"):
                z = a.dropna(subset=[v])
                p = z[z[v] == 1]
                rows.append([dx, hist, k, len(z), z.donor.nunique(), len(p), p.donor.nunique()])
    write(
        pd.DataFrame(
            rows,
            columns="disease history criterion segments people selected_segments selected_people".split(),
        ),
        "cohort",
    )
    _, T, _, _ = pd.read_pickle(W / "cells23/private/scores282122.pkl")
    fr = T["Parent"][
        [
            "IgG dominant",
            "IgA dominant",
            "C1Q macrophages",
            "IL6 fibroblasts",
            "WNT2B fibroblasts",
            "CCR6 T",
        ]
    ]
    a, b = getpair(fr)
    keep = []
    for j in fr:
        compare(a[j], b[j], d.index, keep, "Fraction", j, scope)
    write(pc(keep, 0), "fractions", ["scope"])
    programs = {
        "CCR6 T": ["Residency", "T17"],
        "C1Q macrophages": ["Complement", "Chemokine"],
        "WNT2B fibroblasts": ["Niche", "Inflammatory"],
    }
    rows = []
    details = {}
    for code, name, z in pd.read_pickle(W / "cells23/private/matched.pkl"):
        if code != "282122" or name not in programs:
            continue
        for group, mask in scope.items():
            f = z.loc[z.index.intersection(mask[mask].index)].copy()
            g1, g2 = programs[name]
            f["Gap"] = f[g1] - f[g2]
            if f.donor.nunique() < 6:
                continue
            t = f.groupby("donor")[[g1, g2, "Gap"]].mean()
            details[group, name] = t
            for label in t:
                rows.append(
                    [group, name, label, len(f), len(t), int((t[label] > 0).sum()), *test(t[label])]
                )
    pd.to_pickle(details, Q / "details.pkl")
    s = write(
        pd.DataFrame(
            rows, columns="scope subtype term segments people higher beta lo hi p".split()
        ),
        "scores",
        ["scope"],
    )
    print(s[s.scope.eq("Combined")].round(4).to_string(index=False))


def origins():
    y = pd.read_pickle(W / "origin22/private/282122.pkl")
    assert (
        y.cells.sum() == 746981
        and len(np.load(R / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")) == 23031807
    )
    y = y[y.unit.isin(obs.unit)].copy()
    assert np.array_equal(y.groupby("unit").cells.sum().loc[obs.unit], obs.cells)
    panel = ["IL6", "CXCL1", "CCL2", "IL11", "MMP3", "CXCL8"]
    y["n_Pool"] = y[["n_" + j for j in panel]].sum(1)
    groups = {
        "Fibroblast": y.lineage.eq("Fibroblast"),
        "Mononuclear phagocytes": y.lineage.eq("MonoMac"),
        "WNT2B": y.name.str.startswith("WNT2B+"),
        "IL6": y.name.str.startswith("IL6+"),
        "C1Q": y.name.str.startswith("C1QA+"),
        "IL1B": y.name.str.startswith("IL1B+"),
    }
    groups["Other fibroblasts"] = groups["Fibroblast"] & ~(groups["IL6"] | groups["WNT2B"])
    total = (
        y.groupby("unit")[["n_" + j for j in panel + ["Pool"]]]
        .sum()
        .rename(columns=lambda j: j[2:])
        .loc[obs.unit]
        .set_axis(obs.index)
    )
    shares = {}
    contrib = {}
    within = {}
    props = {}
    parts = []
    rows = []
    comp = []
    for k, mask in groups.items():
        m = (
            y[mask]
            .groupby("unit")
            .sum(numeric_only=True)
            .reindex(obs.unit, fill_value=0)
            .set_axis(obs.index)
        )
        count = m.cells
        w = m[["n_" + j for j in total]].set_axis(total.columns, axis=1)
        shares[k] = 100 * w.div(total.where(total > 0))
        contrib[k] = w.div(obs.cells, axis=0)
        within[k] = w.div(count.where(count >= 20), axis=0)
        props[k] = 100 * count / obs.cells
        a, b = getpair(shares[k])
        for label in a:
            compare(a[label], b[label], d.index, rows, k, label, scope)
        frac = getpair(props[k])
        w0, w1 = getpair(within[k].Pool)
        y0, y1 = getpair(contrib[k].Pool)
        f0, f1 = frac[0] * 0.01, frac[1] * 0.01
        amount = (f1 - f0) * (w0 + w1) / 2
        state = (w1 - w0) * (f0 + f1) / 2
        good = amount.notna()
        np.testing.assert_allclose((amount + state)[good], (y1 - y0)[good])
        for kind, a0, b0 in [
            ("Cell fraction", frac[0], frac[1]),
            ("Per cell", w0, w1),
            ("Contribution", y0, y1),
        ]:
            compare(a0, b0, d.index[good], parts, k, kind, scope)
        for kind, z in [("Abundance", amount), ("Expression", state), ("Total", amount + state)]:
            for group, mask in scope.items():
                t0 = z[mask].dropna()
                t = t0.groupby(d.donor).mean()
                if len(t) < 6 or t.std() < 1e-12:
                    continue
                comp.append([group, k, kind, len(t0), len(t), *test(t)])
    for a in [contrib, shares]:
        np.testing.assert_allclose(a["Fibroblast"], a["IL6"] + a["WNT2B"] + a["Other fibroblasts"])
    pd.to_pickle((shares, contrib, within, props), Q / "origins.pkl")
    s = write(pc(rows, 0), "shares", ["scope", "term"])
    r = write(pc(parts, 0), "changes", ["scope", "term"])
    v = write(
        pd.DataFrame(comp, columns="scope subtype component segments people beta lo hi p".split()),
        "partition",
        ["scope"],
    )
    print(s.query("term=='Pool' and scope in ['Local','Combined']").round(3).to_string(index=False))
    print(v.query("scope=='Local'").round(3).to_string(index=False))


if __name__ == "__main__":
    clinical()
    origins()
