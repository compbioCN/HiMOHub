"""Build public model index only after checking all fitted genes and denominators."""

from prepare42 import *
from scipy.stats import false_discovery_control

plans = json.loads((D / "plans.json").read_text())
meta = {c["key"]: c for cs in plans.values() for c in cs}
fit = pd.read_table(D / "extra_de.tsv", keep_default_na=False)
assert set(fit.key) == set(pd.read_table(D / "extra_models.tsv").key)
output = []
for row in fit.itertuples(index=False):
    c = meta[row.cid]
    k = row.cluster
    assert row.key == row.cid + "__" + k and re.fullmatch("[A-Za-z0-9_.]+", row.key)
    assert 3 <= row.n_case <= c["n_case"] and 3 <= row.n_ref <= c["n_ref"]
    if row.genes == 0:
        continue
    r = pd.read_table(
        D / "tests" / (row.key + ".de.tsv.gz"), keep_default_na=False, quoting=csv.QUOTE_NONE
    )
    assert len(r) == row.genes and r.gene.is_unique and (r.gene != "").all()
    assert np.isfinite(r.drop(columns="gene").values).all()
    assert np.allclose(
        false_discovery_control(r["P.Value"].values), r["adj.P.Val"].values, rtol=1e-8, atol=1e-250
    )
    assert (r["adj.P.Val"] < 0.05).sum() == row.hits
    assert ((r["CI.L"] <= r.logFC) & (r["CI.R"] >= r.logFC)).all()
    m = dict(
        key=row.key,
        cluster=k,
        label=label(k),
        level=level(k),
        n_case=row.n_case,
        n_ref=row.n_ref,
        n_donors=row.n_case + row.n_ref,
        genes=row.genes,
        hits=row.hits,
        profiles=row.profiles,
        small=min(row.n_case, row.n_ref) < 5,
        adjustment="Unadjusted",
    )
    c["models"].append(m)
    output.append(m)
for c in meta.values():
    c["models"].sort(
        key=lambda u: ({"all": 0, "class": 1, "subtype": 2}[u["level"]], -u["n_donors"], u["label"])
    )
    assert c["models"][0]["level"] == "all"
    assert c["models"][0]["n_donors"] == c["n_donors"]
    print(
        c["key"],
        len(c["models"]),
        "models",
        sum(m["genes"] for m in c["models"]),
        "tests",
        sum(m["hits"] for m in c["models"]),
        "q<0.05",
        "all named hits",
        c["models"][0]["hits"],
    )
out = pd.DataFrame(output)
print(out.groupby("level").agg({"key": "size", "genes": "sum", "hits": "sum"}))
print(len(out), out.genes.sum(), out.hits.sum())
write(out, D / "models.tsv")
(D / "models.json.tmp").write_text(json.dumps(plans, ensure_ascii=False, allow_nan=False))
(D / "models.json.tmp").replace(D / "models.json")
