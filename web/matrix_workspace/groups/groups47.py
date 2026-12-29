"""Study-specific contrast models. Never infer labels from assay data or imply patient IDs."""

import json
from pathlib import Path
import numpy as np
from scipy import special

BASE = Path(__file__).resolve().parent
OUT = BASE / "release"
RES = BASE / "results"
RA = "3148_genus"
IBD = "1794_micro"
MASH = "3145_asv"
GS = "m1431_61768d71e580"
MANUAL = "Custom columns"
CLR = {RA: 0.10, IBD: 0.20, MASH: 0.25}
REVISED = set(CLR) | {GS}


def load(p):
    return json.loads(p.read_text())


def patch(index):
    for k, v in load(BASE / "overlay.json").items():
        r = index[k]
        assert r["n"] == v["n"] and r["idx"] == v["idx"]
        r.update(v)


def matrix(svc, k, r, one, two, field):
    x, feature, gene, _ = svc.open_matrix(k, r)
    if k == GS:
        if field == MANUAL and any(17 <= j < 23 for unit in one + two for j in unit):
            raise ValueError(
                "Select whole-tissue arrays only. Each fibroblast arm contains just two arrays."
            )
        return (
            np.log2(1 + np.asarray(x, dtype=float)),
            feature,
            gene,
            "log₂ intensity",
            np.arange(len(x)),
        )
    if k == MASH and any(j >= 41 for unit in one + two for j in unit):
        raise ValueError(
            "Select participant samples only. The last two samples are assay controls."
        )
    ids = [j for unit in one + two for j in unit]
    good = np.flatnonzero((x[:, ids] > 0).mean(1) >= CLR[k])
    if not len(good):
        raise ValueError("No taxon meets the prevalence filter.")
    # CLR is relative to the complete eligible panel, even when inspecting selected rows.
    y = np.log2(np.asarray(x[good], dtype=float) + 0.5)
    y -= y.mean(axis=0, keepdims=True)
    # Sparse array of rows keeps full matrix row indices stable across tabs and downloads.
    z = np.full(x.shape, np.nan)
    z[good] = y
    return z, feature, gene, "log₂ CLR", good


def ordered(out):
    order = np.argsort(out[:, 7], kind="stable")
    p = out[order, 7]
    n = len(p)
    out[order, 8] = np.minimum.accumulate((p * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1)
    return out, order


def hc3(x, ix, one, two, adjustment):
    # Equal sample weights. Standardize both predicted means to the same covariate distribution.
    cols = [a[0] for a in one + two]
    assert all(len(a) == 1 for a in one + two)
    n = len(cols)
    y = x[ix][:, cols]
    v = np.arange(n) < len(one)
    cov = [np.ones(n), v]
    for values in adjustment:
        a = np.asarray(values)[cols]
        cov.extend([a == level for level in np.unique(a)[1:]])
    m = np.column_stack(cov)
    if np.linalg.matrix_rank(m) != m.shape[1] or n - m.shape[1] < 3:
        raise ValueError("Not enough independent observations for this adjustment.")
    df = n - m.shape[1]
    u = np.linalg.solve(m.T @ m, m.T)
    beta = y @ u.T
    h = (u.T * m).sum(1)
    if h.max() >= 0.999999:
        raise ValueError("Excessive leverage in this design.")
    se = np.sqrt(((y - beta @ m.T) ** 2) @ ((u[1] / (1 - h)) ** 2))
    ref = m.mean(0)
    ref[1] = 0
    b = beta @ ref
    a = b + beta[:, 1]
    ok = np.flatnonzero(np.isfinite(se) & (se > 1.0e-12))
    p = 2 * special.stdtr(df, -np.abs(beta[ok, 1] / se[ok]))
    return ordered(
        np.column_stack(
            (
                ix[ok],
                np.full(len(ok), len(one)),
                np.full(len(ok), len(two)),
                a[ok],
                b[ok],
                se[ok],
                np.full(len(ok), df),
                p,
                p,
            )
        )
    )


def calculate(svc, k, r, one, two, meta):
    field = meta["field"]
    x, feature, gene, scale, good = matrix(svc, k, r, one, two, field)
    if field != MANUAL and k in (RA, IBD):
        config = load(BASE / "covariates.json")[k][field]
        out, order = hc3(x, good, one, two, config)
    else:
        out, order = svc.differential(x, one, two, meta["paired"], good)
    return out, order, scale, feature, gene


def run(svc, k, r, d, download=False):
    view = d.get("view", "groups")
    if view == "groups" and not download:
        return {**svc.execute(d), "context": r["context"]}
    if view not in ("compare", "correlation", "enrich") or download and view != "compare":
        raise ValueError("Unknown matrix operation.")
    one, two, meta = svc.design(r, d)
    field = meta["field"]
    adjusted = field != MANUAL and k in (RA, IBD)
    meta["method"] = (
        "Linear model (HC3)" if adjusted else "Paired t test" if meta["paired"] else "Welch t test"
    )
    meta["unit"] = (
        "arrays"
        if k == GS
        else "samples"
        if k == RA
        else "pairs"
        if meta["paired"]
        else "participants"
    )
    meta["note"] = r["context"][field]
    if view == "correlation":
        x, feature, gene, scale, good = matrix(svc, k, r, one, two, field)
        if not {int(d.get(j, "0")) - 1 for j in ("x", "y")} <= set(good):
            raise ValueError("Choose two features included in the current comparison.")
        return dict(**svc.correlation(d, x, one, two, feature), unit=scale)
    if field == MANUAL:
        out, order, scale, feature, gene = calculate(svc, k, r, one, two, meta)
        length = r["m"]
    else:
        info = next(
            q
            for q in r["cache"]
            if q["field"] == field and {q["a"], q["b"]} == {meta["first"], meta["second"]}
        )
        x, feature, gene, _ = svc.open_matrix(k, r)
        length = len(x)
        scale = info["scale"]
        out = np.load(RES / (info["id"] + ".npy"), allow_pickle=False)
        if meta["first"] != info["a"]:
            out[:, [1, 2, 3, 4]] = out[:, [2, 1, 4, 3]]
        order = np.argsort(out[:, 7], kind="stable")
    if d.get("rows"):
        subset = np.asarray(svc.columns(d["rows"], length, 250)) - 1
        out = out[np.isin(out[:, 0], subset)]
        if not len(out):
            raise ValueError("None of the selected features passed the comparison filters.")
        out, order = ordered(out)
        length = len(subset)
    if download:
        labels = ["adjusted_mean1", "adjusted_mean2"] if adjusted else ["mean1", "mean2"]
        hdr = [
            "compare_by",
            "group1",
            "group2",
            "scale",
            "test",
            "row",
            "feature",
            "gene",
            "n1",
            "n2",
            *labels,
            "difference",
            "ci_low",
            "ci_high",
            "p",
            "bh_q",
            "unit",
            "model_details",
        ]

        def records():
            for row in svc.display_rows(out, order, feature, gene):
                yield [
                    field,
                    meta["first"],
                    meta["second"],
                    scale,
                    meta["method"],
                    *row.values(),
                    meta["unit"],
                    meta["note"],
                ]

        return (
            "HiMOHub_" + k + "_comparison.tsv",
            "text/tab-separated-values; charset=utf-8",
            svc.bulk.export(hdr, records()),
        )
    ora, mapped = svc.enrich(out, gene, d.get("library", "bp"))
    if view == "enrich":
        return ora
    ix = (
        order
        if len(out) <= 25000
        else np.r_[order[:3000], order[np.linspace(3000, len(out) - 1, 5000, dtype=int)]]
    )
    return dict(
        summary=meta,
        unit=scale,
        total=len(out),
        requested=length,
        hits=int((out[:, 8] < 0.05).sum()),
        tally=svc.threshold63.register(
            out, ix, key=k, params=d, feature=feature, gene=gene, source_n=length
        ),
        rows=list(svc.display_rows(out, ix, feature, gene)),
        ora=ora,
        mapped=mapped,
        precomputed=field != MANUAL and not d.get("rows"),
    )


def install(cached):
    if hasattr(cached, "run46"):
        return
    svc = cached.svc
    patch(svc.INDEX)
    cached.run46 = cached.run

    def alternate(d, download):
        k, r = svc.source(d)
        if k in REVISED:
            return run(svc, k, r, d, download)
        return cached.run46(d, download)

    cached.run = alternate
    # Align PCA grouping and sample downloads with the study's reviewed whole-tissue arm labels.
    bk = svc.bulk
    resolve = bk.resolve

    def resolve47(d):
        project, k, m = resolve(d)
        if k != GS:
            return project, k, m
        arms = svc.INDEX[k]["fields"]["Disease"]
        m["fields"] = {"group": list(arms)}
        for j, s in enumerate(m["samples"], 1):
            s["group"] = next((a for a, cols in arms.items() if j in cols), "Fibroblast culture")
            s["tissue"] = (
                "Conjunctival whole tissue" if s["group"] in arms else "Primary fibroblasts"
            )
        project = {
            **project,
            "comparisons": [
                dict(x, name="Inflamed pemphigoid vs control (whole tissue)")
                if x["key"] == "ar1025"
                else x
                for x in project["comparisons"]
            ],
        }
        return project, k, m

    bk.resolve = resolve47

    # Keep the secondary bulk custom menu on the same scale and study definitions.
    prior_custom = bk.custom

    def custom47(k, m, d):
        if k != GS:
            return prior_custom(k, m, d)
        if d.get("field") != "group":
            raise ValueError("Choose a whole-tissue group.")
        r = svc.INDEX[GS]
        a, b = d.get("a", ""), d.get("b", "")
        q = dict(field="Disease", a=a, b=b)
        one, two, meta = svc.design(r, q)
        out, order, scale, feature, gene = calculate(svc, k, r, one, two, meta)
        ci = special.stdtrit(out[:, 6], 0.975) * out[:, 5]
        delta = out[:, 3] - out[:, 4]
        values = np.column_stack((delta, delta - ci, delta + ci, out[:, 7], out[:, 8]))
        ids = np.array([feature(j) for j in out[:, 0].astype(int)])
        genes = np.array([gene(j) for j in out[:, 0].astype(int)])
        return (genes, ids, values), dict(
            name=a + " vs " + b,
            method="Welch t test",
            case=len(one),
            ref=len(two),
            scale=scale,
            unit="arrays",
        )

    bk.custom = custom47
