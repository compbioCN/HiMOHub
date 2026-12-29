"""External matched-subset donor profiles. Keep tissue and technology separate."""

from pathlib import Path
import json, numpy as np, pandas as pd, h5py
from perstudy.service import values, _GENES

D = Path(__file__).resolve().parent
W = D.parent
Q = D / "private"
P = W / "perstudy"
O = D / "public"


def collect():
    s = W.parent / "reference_atlas/release"
    r = np.load(s / "analysis_rows.npy", mmap_mode="r")
    assert len(r) == 23031807
    c = json.loads((P / "categories.json").read_text())
    u = pd.read_table(P / "units.tsv")
    with h5py.File(s / "HiMOHub.h5ad") as f:
        don = f["obs/donor/codes"][:][r]
        bad = np.r_[-1, np.flatnonzero(f["obs/donor/categories"].asstr()[:] == "")]
        total = f["obs/total"][:][r].astype("f8")
    cat = pd.read_table(W / "states24/public/State24_catalog.tsv").set_index("cluster")
    assert len(cat) == 258
    old = pd.read_pickle(W / "core25/private/atlas.pkl")
    elig = (
        old[
            old.subset.eq("CA4")
            & old.modality.eq("cell")
            & old.treatment.ne("Post")
            & old.project.ne("GEO/GSE282122")
        ]
        .groupby("project")
        .who.nunique()
    )
    final = []
    genes = ["ICAM1", "VCAM1", "SELE", "SELP"]
    ix = [_GENES.index(j) for j in genes]
    for i, m in u[(u.keep > 0) & u.project.isin(elig[elig >= 8].index)].groupby("id"):
        z = np.load(P / "data" / str(i) / "cell.npz")
        p = m.project.iloc[0]
        row = z["row"]
        order = np.concatenate([np.arange(a, b) for a, b in zip(m.a, m.b)])
        assert np.array_equal(row, r[order])
        cl = np.array(c["cluster"])[z["cluster"]]
        assert pd.Index(cl).isin(cat.index).all()
        key = pd.DataFrame(
            {k: z[k] for k in ["tissue", "arm", "modality", "diagnosis_code", "treatment", "site"]}
        )
        key["who"] = don[order]
        key["project"] = p
        key["study"] = i
        code = key.groupby(key.columns.tolist(), sort=False).ngroup().values
        h = key.assign(index=code).drop_duplicates("index").set_index("index")
        for k in ["arm", "modality", "tissue", "diagnosis_code", "site", "treatment"]:
            h[k] = h[k].map(dict(enumerate(c[k]))).fillna("")
        mask = {
            "CA4": cl == "Endothelial.02",
            "Venous": np.isin(cl, ["Endothelial.09", "Endothelial.04", "Endothelial.20"]),
        }
        for name, v in {
            **mask,
            "Plasma": np.char.startswith(cl, "Plasma."),
            "MonoMac": np.char.startswith(cl, "MonoMac."),
            "IgG": np.isin(cl, cat.index[cat.name.str.startswith("IGHG")]),
            "IL1B": cl == "MonoMac.09",
        }.items():
            h[name] = np.bincount(code, weights=v * 1.0, minlength=len(h))
        h = h[
            (h.CA4 >= 20)
            & (h.Venous >= 20)
            & ~h.who.isin(bad)
            & (h.treatment != "Post")
            & (h.modality == "cell")
        ]
        if h.who.nunique() < 8:
            continue
        y = values(i, ix)
        for k, v in mask.items():
            ids = np.flatnonzero(v)
            depth = total[order[ids]]
            raw = pd.DataFrame(np.expm1(y[ids].astype("f8")) * depth[:, None] / 1e4, columns=genes)
            num = raw.assign(depth=depth).groupby(code[ids]).sum().loc[h.index]
            missing = raw.isna().groupby(code[ids]).any().loc[h.index]
            l = np.log2(1 + num[genes].mask(missing).div(num.depth, axis=0) * 1e6)
            h[k + " | Adhesion"] = l.mean(axis=1, skipna=False)
            h[k + " | Arrest"] = l[genes[:2]].mean(axis=1, skipna=False)
            h[k + " | Rolling"] = l[genes[2:]].mean(axis=1, skipna=False)
        print(
            i,
            h.who.nunique(),
            h[h.Plasma >= 20].who.nunique(),
            h[h.MonoMac >= 20].who.nunique(),
            h.tissue.mode()[0],
            flush=True,
        )
        final.append(h)
    pd.to_pickle(pd.concat(final, ignore_index=True), Q / "external.pkl")


if __name__ == "__main__":
    collect()
