"""Review project-specific Leiden communities against the fixed reference atlas cell identities."""

from common import *
from collections import Counter
import multiprocessing as mp, re, pandas as pd

G = ~np.array(
    [
        bool(re.search("^(MT-|RPL[0-9]|RPS[0-9]|RPLP[0-9]|MALAT1$|NEAT1$|XIST$|RPSA$)", x))
        for x in genes
    ]
)


def work(i):
    p, info = project(i)
    with np.load(p / "layout.npz") as v:
        local = v["local"]
        lin = v["lineage"]
        sub = v["subtype"]
    L = [t["label"] for t in info["fields"]["lineage"]]
    U = [t["label"] for t in subtitles[i]["subtypes"]]
    V = [t["key"] for t in subtitles[i]["subtypes"]]
    n = len(local)
    lu = np.bincount(lin * len(U) + sub, minlength=len(L) * len(U)).reshape(len(L), -1)
    assert np.all((lu > 0).sum(0) == 1)
    parent = lu.argmax(0)
    assert np.array_equal(parent[sub], lin)
    X = np.bincount(local * len(L) + lin, minlength=(local.max() + 1) * len(L)).reshape(-1, len(L))
    Y = np.bincount(local * len(U) + sub, minlength=(local.max() + 1) * len(U)).reshape(-1, len(U))
    assert np.array_equal(X.sum(1), Y.sum(1)) and X.sum() == n
    with np.load(p / "genes.npz") as h:
        var = h["variance"]
        total = h["sum"]
        measured = h["measured"]
        detect = h["detect"]

    def mat(k):
        with np.load(p / (k + "_agg.npz")) as h:
            return h["s"].astype("d"), h["p"], h["n"]

    lm = mat("lineage")
    lN = np.bincount(lin)

    def marks(mat, j, N, par=None):
        s, b, c = [x[:, j] for x in mat]
        tt, tp, nn = (total, detect, measured) if par is None else [x[:, par] for x in lm]
        m = nn - c
        u = N
        v = n - N if par is None else lN[par] - N
        mu = s / np.maximum(c, 1)
        bg = (tt - s) / np.maximum(m, 1)
        frac = b / np.maximum(c, 1)
        fd = frac - (tp - b) / np.maximum(m, 1)
        cand = (
            G
            & (c >= max(5, u * 0.8))
            & (m >= max(5, v * 0.8))
            & (mu > bg)
            & (frac >= 0.1)
            & (fd > 0)
        )
        rank = (mu - bg) * np.sqrt(frac * np.maximum(fd, 0)) / np.sqrt(var + 0.02)
        hits = np.where(cand)[0]
        order = hits[np.argsort(-rank[hits], kind="stable")[:10]]
        return [
            dict(
                gene=str(genes[x]),
                delta=round(float(mu[x] - bg[x]), 5),
                pct=round(float(frac[x] * 100), 2),
                background_pct=round(float((frac[x] - fd[x]) * 100), 2),
                n=int(c[x]),
                other=int(m[x]),
            )
            for x in order
        ]

    output = {}
    for k in ["lineage", "subtype", "local"]:
        m = lm if k == "lineage" else mat(k)
        result = []
        for j, cl in enumerate(info["fields"][k]):
            ncl = cl["n"]
            par = int(parent[j]) if k == "subtype" else None
            comp = "Other " + L[par] if par is not None else "Other project profiles"
            geneset = marks(m, j, ncl, par)
            # A lineage may have no other sufficiently represented subtype. Do not imply subgroup specificity.
            if par is not None and (ncl < 5 or lN[par] - ncl < 5):
                comp = "Other project profiles"
                geneset = marks(m, j, ncl)
            top = " | ".join(g["gene"] for g in geneset[:5])
            row = dict(
                label=U[j] if k == "subtype" else cl["label"],
                n=ncl,
                markers=top,
                comparison=comp,
                support=geneset,
            )
            if k == "subtype":
                row.update(lineage=L[par], code=V[j])
            if k == "local":

                def ranks(names, v):
                    return [
                        dict(label=names[u], n=int(v[u]), fraction=round(float(v[u] / ncl), 7))
                        for u in np.argsort(-v, kind="stable")[:3]
                        if v[u] > 0
                    ]

                a = X[j]
                b = Y[j]
                cls = ranks(L, a)
                subs = ranks(U, b)
                assert a.sum() == ncl and cls[0]["label"] == cl["label"].split(" · ", 1)[1]
                main = int(a.argmax())
                us = int(b.argmax())
                row.update(
                    cluster="L" + str(j + 1),
                    lineage=L[main],
                    subtype=U[us],
                    lineage_purity=cls[0]["fraction"],
                    subtype_purity=subs[0]["fraction"],
                    lineages=cls,
                    subtypes=subs,
                    lineage_markers=output["lineage"][main]["markers"],
                    subtype_markers=output["subtype"][us]["markers"],
                    subtype_comparison=output["subtype"][us]["comparison"],
                    subtype_parent=L[parent[us]],
                    subtype_code=V[us],
                )
            result.append(row)
        output[k] = result
    assert sum(row["n"] for row in output["local"]) == n
    dump(output, target(i) / "annotation.json")
    return dict(
        id=i,
        project=info["project"],
        n=n,
        clusters=len(X),
        lineages=len(L),
        subtypes=len(U),
        lineage_majority=int((X.max(1) > X.sum(1) / 2).sum()),
        subtype_majority=int((Y.max(1) > Y.sum(1) / 2).sum()),
        dominant_class_profiles=int(X.max(1).sum()),
        dominant_subtype_profiles=int(Y.max(1).sum()),
    )


if __name__ == "__main__":
    with mp.Pool(3) as pool:
        rows = pool.map(work, range(260))
    df = pd.DataFrame(rows)
    df.to_csv(HERE / "annotation_audit.tsv", sep="\t", index=False)
    print(df.select_dtypes(include="number").sum())
    for k in ["local", "lineage", "subtype"]:
        allrows = []
        for row in rows:
            a = json.loads((target(row["id"]) / "annotation.json").read_text())[k]
            for v in a:
                r = {h: o for h, o in v.items() if h not in ("lineages", "subtypes", "support")}
                for h in ("lineages", "subtypes"):
                    if h in v:
                        r[h] = " | ".join(t["label"] + " (" + str(t["n"]) + ")" for t in v[h])
                allrows.append(dict(id=row["id"], project=row["project"], **r))
        pd.DataFrame(allrows).to_csv(
            HERE / ("annotation_" + k + ".tsv.gz"),
            sep="\t",
            index=False,
            compression={"method": "gzip", "mtime": 0},
        )
