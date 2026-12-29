"""Independent point-estimate and output checks. Only summary rows are emitted."""

from read import *
from sklearn.metrics import roc_auc_score
from itertools import combinations
from qa_pdf import audit
import hashlib

records = []
for name in ["S93", "S94"]:
    issues, docs, _ = audit(name, W.parent / "output")
    assert not issues, issues
    assert len(docs) == 11 and min(d[3] for d in docs) >= 9 and not any(d[5] for d in docs)
    records.append([name, "vector_PDFs_audited", len(docs)])
for pref, store in [("Clinical29_", src), ("Clinical29_Full_", src / "full")]:

    def get(k):
        return pd.read_table(O / f"{pref}{k}.tsv")

    s = pd.read_pickle(store / "profiles.pkl")[1]
    for key, u in [("All", s), ("Remission", s[s.endoremiss.eq(1)])]:
        n = u.pid.nunique()
        for lab in ["S100", "IFN", "A8/A9"]:
            vals = []
            for _, g in u.groupby("pid"):
                for a, b in combinations(g["T" + lab], 2):
                    vals.append([g.case.any(), a, b, 2 / len(g) / (len(g) - 1)])
            case, a, b, w = np.array(vals).T
            one = roc_auc_score(np.r_[case, case], np.r_[a, b], sample_weight=np.r_[w, w])
            two = roc_auc_score(case, np.maximum(a, b), sample_weight=w)
            df = get("sampling")
            expected = df[
                (df.scope == key)
                & (df.panel == lab)
                & (df.target == "Any region")
                & df.right.eq("One")
            ].iloc[0]
            np.testing.assert_allclose(
                [n, one, two, two - one],
                [expected.people, expected.right_auc, expected.left_auc, expected.difference],
                atol=1e-9,
            )
        records.append([pref + key, "independent_AUROCs_checked", 6])
    for key, d in pd.read_pickle(store / "longitudinal.pkl").items():
        q = get("change")
        for label in ["IFN", "S100", "A8/A9"]:
            x = d.pivot(index="person", columns="visit", values=label)
            delta = (x.W52 - x.W0).dropna()
            r = q[(q.study == key) & (q.panel == label) & q.group.eq("All pairs")].iloc[0]
            np.testing.assert_allclose([delta.mean(), len(delta)], [r.delta, r.n], atol=1e-9)
        records.append([pref + key, "changes_checked", 3])
for p in sorted(O.glob("Clinical29*.tsv")):
    df = pd.read_table(p)
    assert len(df) > 0 and not set(df) & {
        "pid",
        "person",
        "who",
        "sample",
        "id",
        "subject",
        "donor",
        "title",
    }
    for col in ["q", "p"]:
        if col in df:
            assert df[col].between(0, 1).all()
print(pd.DataFrame(records).to_string(index=False, header=False))
