"""Compare independent molecular responses to two pairs of local markers."""

from pathlib import Path
import numpy as np, pandas as pd, sys
from scipy import stats as st
from multiprocessing import Pool
from types import SimpleNamespace

W = Path(__file__).resolve().parents[1]
O = W / "convergence/public"
R = W.parent
sys.path.insert(0, str(R / "program_catalog/discovery"))
import transfer as tx

dictionary = (
    pd.read_table(R / "paired_tissues/space/public/genes.tsv")
    .groupby("signal")
    .gene.apply(list)
    .to_dict()
)
markers = (
    pd.read_table(W / "clinical/public/Markers.tsv")
    .set_index("panel")
    .genes.str.split(", ")
    .to_dict()
)
terms = ["IFNpair", "NeutrophilPair", "S100", "Early", "Tcell"]
book = {k: markers[k] for k in terms}
book.update({k: dictionary[k] for k in "MTEF"})
tx.genes = [a for v in book.values() for a in v]
assert len(tx.genes) == len(set(tx.genes))


def test(s):
    D, Y = tx.design(s)
    ids = D[:, 1] == 1
    X = np.delete(D[ids], 1, axis=1)
    A = Y.iloc[ids]
    if len(A) - np.linalg.matrix_rank(X) < 13:
        return
    v = {}
    for k, L in book.items():
        g = A.columns.intersection(L)
        if len(g) < (len(L) if k in terms[:3] else max(2, 2 * len(L) / 3)):
            return
        y = A[g].mean(axis=1).values
        v[k] = st.zscore(y)
    t = pd.DataFrame(v)
    if not np.isfinite(t.values).all():
        return
    design = np.column_stack([t[terms[:2] + list("MTEF")], X])
    if np.linalg.matrix_rank(design) < np.linalg.matrix_rank(X) + 6:
        return
    b = np.linalg.lstsq(design, t[terms[2:]], rcond=None)[0]
    return [
        dict(
            project=s.project,
            block=s.block,
            idx=s.idx,
            site=s.compartment,
            disease=s.disease_id,
            assay=s.assay,
            unit=s.unit,
            n=len(t),
            outcome=k,
            CXCL9_10=x,
            CXCL8_S100A12=y,
            delta=y - x,
        )
        for k, x, y in zip(terms[2:], *b[:2])
    ]


T = tx.read(tx.B / "contexts.tsv")
T = T[
    T.design.eq("case_ref")
    & (T.n1.astype(int) >= 15)
    & ~T.compartment.isin(["Blood", "PBMC", "Leukocytes", "Sputum"])
].copy()
T = T[
    ~T.project.str.contains(
        "14509$|IBDome|IBDverse|GSE14887[71]|GSE201827|GSE178228", case=False, regex=True
    )
]
with Pool(4) as pool:
    l = pool.map(
        test,
        [
            SimpleNamespace(**r)
            for r in T.assign(N=T.n1.astype(int))
            .sort_values(["N", "idx"], ascending=[False, True])
            .to_dict("records")
        ],
    )
d = pd.DataFrame([j for row in {k[0]["block"]: k for k in l[::-1] if k}.values() for j in row])
d.to_csv(O / "Bulk_pairs.tsv", sep="\t", index=False)
print(d.groupby("site").size() // 3)
rows = []


def est(k, label, t):
    c = st.ttest_1samp(t, 0)
    lo, hi = c.confidence_interval()
    return dict(outcome=k, scope=label, n=len(t), beta=t.mean(), lo=lo, hi=hi, p=c.pvalue)


for k, y in d.groupby("outcome"):
    for label, v in [
        ("All", y),
        (
            "No skin or gut",
            y[~y.site.str.lower().str.contains("colon|skin|ile|rect|intest|duoden|gut")],
        ),
    ]:
        rows.append(est(k, label, v.delta))
    rows.append(est(k, "Disease means", y.groupby("disease").delta.mean()))
s = pd.DataFrame(rows)
s["q"] = st.false_discovery_control(s.p)
print(s.round(4).to_string(index=False), d.disease.nunique(), d.n.sum() // 3)
s.to_csv(O / "Bulk_tests.tsv", sep="\t", index=False)
