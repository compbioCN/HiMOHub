from pathlib import Path
import pandas as pd, numpy as np, sys
from scipy import stats as st
import statsmodels.api as sm

H = Path(__file__).resolve().parent
P = H / "public"
R = H.parents[1]
D = R / "paired_tissues"
D16 = R / "regulatory_evidence"


def read(f):
    return pd.read_table(f, keep_default_na=False)


def save(data, key, corr=False):
    t = pd.DataFrame(data)
    assert not set(t.columns) & {
        "subject",
        "sid",
        "sample",
        "person",
        "id",
        "donor",
        "Patient",
        "GSM",
    }
    if corr:
        t["q"] = st.false_discovery_control(t.p)
    t.to_csv(P / (key + ".tsv"), sep="\t", index=False, float_format="%.11g")
    return t


sets = read(D / "space/public/genes.tsv").groupby("signal").gene.apply(list).to_dict()
sets["Four"] = ["CXCL9", "CXCL10", "CXCL8", "S100A12"]
sets["Effector"] = ["GZMA", "GZMB", "GZMH", "PRF1", "GNLY", "CCL5"]
sets["S100clean"] = [k for k in sets["S100"] if k not in sets["Four"]]
sets["CXCL"] = ["CXCL9", "CXCL10"]
sets["Innate"] = ["CXCL8", "S100A12"]
markers = sets["Four"]
for g in markers:
    sets[g] = [g]
series = {
    "PsO": ("14509", {"0": 0, "1": 1, "12": 12}),
    "Stable": ("148877", {"D-07": -7, "D001": 1, "D007": 7, "D015": 15}),
    "Acute": ("148871", {"SCREENING": 0, "V3 DAY 12": 12, "V4 DAY 28": 28, "V6 DAY 84": 84}),
}


def align(a, b):
    return (a - b.mean()) / b.std(ddof=1)


def process(raw):
    _, p, *_ = pd.read_pickle(R / "multiomics/response/paired14.pkl")
    cache = pd.read_pickle(D / "subtypes/anchors.pkl")
    out = {}
    genes = []
    C = cache["PsO skin"]
    scores = {}
    for cohort, (name, times) in series.items():
        first = next(iter(times))
        b, l = raw[name, first]
        keep = {k: sorted(set(b) & set(l) & set(v)) for k, v in sets.items()}
        keep = {k: v for k, v in keep.items() if v}
        assert len(keep["Four"]) == 4 and set(keep["Early"]).isdisjoint(keep["S100"])
        for k, v in keep.items():
            genes.append(dict(cohort=cohort, panel=k, n=len(v), genes="|".join(v)))
        for w, when in times.items():
            frames = []
            for j, site in enumerate(["Blood", "Local"]):
                base = raw[name, first][j]
                u = raw[name, w][j]
                assert base.index.is_unique and u.index.is_unique

                def proj(x):
                    return pd.DataFrame(
                        {k: align(x[v], base[v]).mean(axis=1) for k, v in keep.items()}
                    )

                z = align(proj(u), proj(base))
                assert np.isfinite(z).all().all()
                if cohort == "PsO":
                    pasi = pd.concat(
                        [p[d, "skin", when] for d in ("adalimumab", "ustekinumab")]
                    ).sort_index()
                    assert pasi.index.equals(z.sort_index().index)
                    y, ind, arm = cache["PsO blood" if j == 0 else "PsO skin"]
                    assert np.allclose(pasi.values, ind[when].values)
                    mapped = (
                        y.xs(when, axis=1, level=1)
                        .set_axis(pasi.index)
                        .rename(columns={"IFN": "AxisIFN"})
                    )
                    z = z.join(mapped)
                    z["PASI"] = pasi
                    z["Drug"] = arm.set_axis(pasi.index).eq("adalimumab").astype(int)
                    assert z.Drug.sum() == 28
                frames.append(z)
            assert frames[0].index.equals(frames[1].index)
            scores[cohort, when] = frames
        for w, when in list(times.items())[1:]:
            start = scores[cohort, times[first]]
            end = scores[cohort, when]
            ids = start[0].index.intersection(end[0].index)
            out[cohort, when] = [q.loc[ids].reset_index(drop=True) for q in [*start, *end]]
    save(genes, "genes")
    pd.to_pickle(out, H / "private.pkl")
