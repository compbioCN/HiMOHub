"""Supplemental paired checks restricted to mixed captures and a fixed panel. No significance calls."""

from summarize import *


def uc():
    a = Data("231993")
    lookup = {r["sample_id"]: r for r in geos(a.pr)}
    for f in files("231993"):
        r = lookup[f["name"].split("_")[0]]
        v = char(r)
        group = v["sample group"]
        if group == "HC":
            continue
        assert group in ("UC", "UC-self control")
        d = v["individual"] + "_" + group
        attr = dict(label=group, pair=v["individual"])
        m = mtx(f["file_id"])
        assert m.shape[0] == len(set(vec(f["barcode_file"])))
        feat = parse_features(f["feature_file"])
        typ = "whole colon sample"
        a.add(
            f["file_id"],
            [f["barcode_file"], f["feature_file"]],
            m,
            feat,
            [d] * m.shape[0],
            {d: attr},
            [typ] * m.shape[0],
            {typ: "All_captured"},
            r["sample_id"],
        )
    a.save(
        "UC_colon_pairs",
        "02.02",
        "ulcerative colitis",
        "colon",
        "inflamed vs normal ascending colon in same patient; anatomical site confounded",
        "pair",
        "UC",
        "UC-self control",
        "descriptive",
    )


def paired(job, meaning, certainty):
    folder = here / "descriptive" / job
    s = tsv(folder / "pseudobulk.tsv")
    fs = tsv(folder / "features.tsv.gz")
    sy = [r["symbol"] for r in fs]
    panel = [r["symbol"] for r in tsv(P / "scripts/frozen_panel.tsv")] + ["PRKAA2", "FGF13"]
    idx = [sy.index(y) for y in dict.fromkeys(panel) if sy.count(y) == 1]
    m = sp.load_npz(folder / "counts.npz")
    assert all(int(r["cells"]) >= 100 and int(r["umi"]) >= 1e4 for r in s)
    pairs = sorted(set(t["pair"] for t in s))
    assert len(pairs) == 4
    aa = {(v["pair"], v["arm"]): i for i, v in enumerate(s)}
    xm = np.log2(1 + 1e6 * (m[:, idx].toarray() / m.sum(axis=1).A))
    y = np.array([xm[aa[p, "case"]] - xm[aa[p, "control"]] for p in pairs])
    for i, k in enumerate(idx):
        vals = y[:, i]
        yield dict(
            project=tsv(folder / "summary.tsv")[0]["source"],
            contrast=job,
            label=meaning,
            pair_evidence=certainty,
            matrix="All_captured",
            symbol=sy[k],
            pairs=len(vals),
            up=int(sum(vals > 0)),
            down=int(sum(vals < 0)),
            ties=int(sum(vals == 0)),
            mean_difference=float(vals.mean()),
            median_difference=float(np.median(vals)),
            scale="log2(1+CPM)",
            role="descriptive",
        )


if __name__ == "__main__":
    uc()
    a = list(
        paired("UC_colon_pairs", "inflamed minus normal ascending colon", "author individual code")
    )
    b = list(
        paired(
            "PD_PBMC_pairs",
            "post-treatment minus pre-treatment",
            "series design plus sequence number; provisional",
        )
    )
    tab(here / "descriptive" / "paired_panel.tsv", a + b)
