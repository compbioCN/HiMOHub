"""Counts computed per donor and narrowly matched source labels. All states originate in ileum for A/B."""

from common import *

rng = np.random.default_rng(131010)
a = json.load(open(M / "donors.json"))
out = []
qc = []
dec = []
sensitivity = []
by_cells = []
states = [("inflamed", "normal"), ("uninflamed", "normal"), ("inflamed", "uninflamed")]
subtypes = [
    "all",
    "enterocyte of epithelium proper of ileum",
    "ileal goblet cell",
    "intestinal crypt stem cell of small intestine",
]


def assay(g, sub="all", cut=20):
    q = []
    for r in g:
        n, m, v = (
            [r[k] for k in ["cells", "umi", "gene"]]
            if sub == "all"
            else r["sub"].get(sub, [0, 0, 0])
        )
        if n < cut or m < 10000:
            continue
        q.append(dict(r, n=n, m=m, v=v, cpm=1e6 * v / m, y=np.log2(1 + 1e6 * v / m)))
    return q


def test(g, extras=False):
    args = [
        [r["y"] for r in g],
        [r["x"] for r in g],
        [r["sex"] == "male" for r in g],
        [r["age"] / 10 for r in g],
    ]
    if extras:
        args.extend([[np.log2(r["m"] / r["n"]) for r in g], [np.log2(r["n"]) for r in g]])
    return fit(*args)


def decompose(g, labs, key, by_cell=False):
    # T_i,k = subtype contribution to donor's total epithelial CPM.
    # W_i,k = share of donor's epithelial UMIs contributed by subtype k.
    # Tbar_k = Wbar_k * Rbar_k. Split both changes at their midpoint.
    d = []
    for label in labs:
        b = [r for r in g if r["state"] == label]
        m = np.array([r["m"] for r in b])[:, None]
        mat = np.asarray([[r["sub"].get(k, [0, 0, 0]) for k in subs] for r in b])
        if by_cell:
            w = mat[:, :, 0] / mat[:, :, 0].sum(1, keepdims=True)
            v = w * np.divide(
                1e6 * mat[:, :, 2], mat[:, :, 1], where=mat[:, :, 1] > 0, out=np.zeros_like(w)
            )
        else:
            w = mat[:, :, 1] / m
            v = 1e6 * mat[:, :, 2] / m
        assert np.allclose(w.sum(1), 1)
        if not by_cell:
            assert np.allclose(v.sum(1), [r["cpm"] for r in b])
        # Original cohort, then donor bootstrap within group.
        weights = np.vstack(
            (np.ones(len(b)), rng.multinomial(len(b), np.full(len(b), 1 / len(b)), 4000))
        ) / len(b)
        d.append((weights @ w, weights @ v))
    (w1, v1), (w0, v0) = d
    ok = (w1 > 0) & (w0 > 0)
    r1 = np.divide(v1, w1, where=ok, out=np.zeros_like(v1))
    r0 = np.divide(v0, w0, where=ok, out=np.zeros_like(v0))
    comp = (r1 + r0) * (w1 - w0) / 2
    rate = (w1 + w0) * (r1 - r0) / 2
    unk = (v1 - v0) * (~ok)
    assert np.allclose(comp + rate + unk, v1 - v0, atol=1e-10)
    for label in ["all"] + subtypes[1:]:
        sel = np.asarray([label == "all" or label == k for k in subs])
        row = dict(
            key,
            subtype=label,
            CPM_1=v1[0, sel].sum(),
            CPM_0=v0[0, sel].sum(),
            UMI_share_1=w1[0, sel].sum(),
            UMI_share_0=w0[0, sel].sum(),
        )
        for metric, z in [("total", v1 - v0), ("mix", comp), ("rate", rate), ("unresolved", unk)]:
            vals = z[:, sel].sum(1)
            row[metric] = vals[0]
            row[metric + "_lo"], row[metric + "_hi"] = np.quantile(vals[1:], [0.025, 0.975])
        if by_cell:
            for t in ["1", "0"]:
                row["cell_share_" + t] = row.pop("UMI_share_" + t)
            by_cells.append(row)
        else:
            dec.append(row)


for k, g in a.items():
    for sub in subtypes if k in ["A", "B"] else ["all"]:
        d = assay(g, sub)
        for (label,), v in sorted(grp(d, "state").items()):
            qc.append(
                dict(
                    dataset=k,
                    state=label,
                    subtype=sub,
                    donors=len(v),
                    cells=sum(r["n"] for r in v),
                    library=sum(r["m"] for r in v),
                    ROBO2_counts=sum(r["v"] for r in v),
                    detected_donors=sum(r["v"] > 0 for r in v),
                    median_CPM=np.median([r["cpm"] for r in v]),
                    mean_CPM=np.mean([r["cpm"] for r in v]),
                    median_cell_share=np.median([r["n"] / r["cells"] for r in v]),
                )
            )
        if k not in ["A", "B"]:
            continue
        for h, l in states:
            key = dict(dataset=k, group1=h, group0=l)
            b = [dict(r, x=int(r["state"] == h)) for r in d if r["state"] in [h, l]]
            n1 = sum(r["x"] for r in b)
            if min(n1, len(b) - n1) < 5:
                continue
            out.append(dict(key, subtype=sub, n1=n1, n0=len(b) - n1, **test(b)))
            if sub != "all":
                continue
            subs = sorted({q for r in b for q in r["sub"]})
            decompose(b, [h, l], key)
            decompose(b, [h, l], key, True)
            for tag, v in [
                ("depth_adjusted", b),
                (">=100_epithelial_cells", [r for r in b if r["n"] >= 100]),
            ]:
                n = sum(r["x"] for r in v)
                if min(n, len(v) - n) >= 5:
                    sensitivity.append(
                        dict(
                            key, check=tag, n1=n, n0=len(v) - n, **test(v, tag == "depth_adjusted")
                        )
                    )
            for fields in [("age", "sex"), ("chip",), ("enzyme",), ("gem",), ("bead",)]:
                # Only compare donors sharing a stratum. Fixed stratum effects, no additional covariates.
                parts = [
                    v
                    for u, v in grp(b, *fields).items()
                    if "" not in u and len({r["x"] for r in v}) == 2
                ]
                v = [r for u in parts for r in u]
                n = sum(r["x"] for r in v)
                if min(n, len(v) - n) < 5:
                    continue
                fac = np.repeat(np.arange(len(parts)), [len(u) for u in parts])
                z = fit(
                    [r["y"] for r in v],
                    [r["x"] for r in v],
                    *[fac == i for i in range(1, len(parts))],
                )
                sensitivity.append(
                    dict(
                        key,
                        check="within_" + "_".join(fields),
                        n1=n,
                        n0=len(v) - n,
                        strata=len(parts),
                        **z,
                    )
                )
adjust(out)
adjust(sensitivity)
save("sc_qc.tsv", qc)
save("sc_effects.tsv", out)
save("sc_sensitivity.tsv", sensitivity)
save("decomposition.tsv", dec)

save("cell_mix.tsv", by_cells)
