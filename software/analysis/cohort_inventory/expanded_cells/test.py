from lookup import *

assert len(list(select())) == 1304 and len(list(select(include_description=True))) == 1445
assert len(list(select(disease="08.01"))) == 140
assert not list(select("invalid accession"))
assert cell("NO_SOURCE", 0)["status"] == "no_file"
for r in list(select())[::101]:
    f = r["file_id"]
    X, o, m = load(f)
    c = int(o["source_column"][-1])
    a = cell(f, c)
    assert a["row"] == X.shape[0] - 1 and a["total_umi"] == int(o["total_umi"][-1])
    assert sum(a["nonzero"].values()) == X[-1].sum()
    assert cell(f, -1)["status"] == "not_retained_or_outside"
    assert cell(f, c, "GENE_NOT_ON_PANEL")["status"] == "not_in_panel"
    assert cell(f, c, genes[int(np.where(~m)[0][0])])["count"] is None
assert all((root / r["path"]).stat().st_size == int(r["bytes"]) for r in annotation)
print("PASS retrieval tests, 13 shards")
