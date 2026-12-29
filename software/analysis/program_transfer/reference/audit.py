from base import *

g = list(rd("bulk_models.tsv"))
m = list(rd("sc_models.tsv"))
q = list(rd("sc_studies.tsv"))
x = list(rd("cross.tsv"))
b = list(rd("bulk_units.tsv.gz"))
z = list(rd("sc_units.tsv.gz"))
assert len(g) == 654 and len(m) == 78 and len(q) == 13 and len(x) == 78 and len(z) == 3404
assert len({(r["id"], r["donor"]) for r in z}) == len(z)
assert len({r["sample_hash"] for r in b}) == 24549
assert all(int(r["shared"]) == 0 for r in rd("overlap.tsv") if r["scope"] == "primary_ileum")


def strict(r):
    return r["reference_class"] == "explicit_healthy"


def summary():
    for did in sorted({r["disease_id"] for r in g + m}):
        a = [r for r in g if r["disease_id"] == did and r["design"] == "case_ref"]
        c = [r for r in m if r["disease_id"] == did]
        yield dict(
            disease_id=did,
            bulk_case_ref=len(a),
            bulk_explicit=sum(map(strict, a)),
            bulk_explicit_blocks=len({r["block"] for r in a if strict(r)}),
            sc_main=len(c),
            sc_explicit=sum(map(strict, c)),
        )


save("coverage.tsv", summary())
p = [r["contrast"] for r in q if r["main"] == "1"]
print(
    "11 main raw label matches",
    [
        (r["a"], r["b"], r["raw_label_match"])
        for r in x
        if r["a"] in p and r["b"] in p and r["raw_label_match"] != "0"
    ],
)
print(
    "bulk_models", len(g), "mappings", len(b), "unique samples", len({r["sample_hash"] for r in b})
)
for ls in [m, g]:
    print(Counter(t["reference_class"] for t in ls))
print("main cells", len(z), "lineage donor pairs", len({r["donor"] for r in z}), "donor keys")
print("PASS")
