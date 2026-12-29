from collect import *
from sets import enrich

records = []
for i in (575, 1449):
    for r in f[f.idx == i].itertuples():
        d = pd.read_table(r.path)
        for tag in (
            [t.split(".", 1)[1] for t in d.columns if t.startswith("logFC.")]
            if i == 575
            else [r.name.split("_")[2] + " vs norm"]
        ):
            key = "legacy" + str(i) + "c" + str(len(records))
            if i == 575:
                g = d["SYMBOL"]
                ids = d["ENSEMBL"]
                b = d["logFC." + tag]
                p = d["P.Value." + tag]
                q = d["adj.P.Val." + tag]
            else:
                g = d["Symbol"]
                ids = d["EntrezGeneID"].astype(str)
                b = d["Log Fold-change"]
                p = q = pd.Series(np.full(len(d), np.nan))
            j = b.notna()
            b = b[j].to_numpy(float)
            p = p[j].to_numpy(float)
            q = q[j].to_numpy(float)
            clean = lambda v: np.array(
                [
                    str(x)[:70] if re.fullmatch(r"[A-Za-z0-9_.-]+", str(x)) else ""
                    for x in v[j].fillna("")
                ]
            )
            genes = clean(g)
            ids = clean(ids)
            np.savez(
                W / "tests" / (key + ".npz"),
                gene=genes,
                feature=ids,
                effect=b,
                lo=np.full_like(b, np.nan),
                hi=np.full_like(b, np.nan),
                p=p,
                q=q,
            )
            z = enrich(genes, b, p, q)
            np.save(W / "tests" / (key + ".npy"), z)
            records.append(
                dict(
                    key=key,
                    idx=i,
                    name=tag,
                    case="?",
                    ref="?",
                    unit="sample counts unavailable",
                    method="Deposited results only"
                    + ("" if i == 575 else " · fold changes without P values"),
                    scale="log fold change",
                    rows=len(b),
                    imported=True,
                )
            )
(W / "imported.json").write_text(json.dumps(records))
