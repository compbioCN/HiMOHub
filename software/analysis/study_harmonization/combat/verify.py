from summarize import *
import math

a = tsv(here / "label_audit.tsv")
x = [r for r in a if int(r["selected"])]
assert len(a) == len(set(z["sample"] for z in a)) == 35
assert len(x) == len(set(z["donor"] for z in x)) == 33
assert collections.Counter((z["source"], z["manifest"], z["disease_field"]) for z in x) == {
    ("Sepsis", "Sepsis", "COVID-19"): 23,
    ("HV", "normal", "normal"): 10,
}
assert sum(int(z["cells"]) for z in a) == 256333
(q,) = tsv(out / "summary.tsv")
assert int(q["eligible"]) == sum(int(z["cells"]) for z in x)
assert all(
    int(z["n1"]) >= 3 and int(z["n0"]) >= 3 for z in tsv(out / "tests.tsv") if z["status"] == "ok"
)
s = tsv(out / "state.tsv")
comp = tsv(out / "composition.tsv")
tests = tsv(out / "tests.tsv")
j = out / q["job"]
qc = tsv(j / "qc.tsv")
meta = tsv(j / "pseudobulk.tsv")
assert set(z["donor"] for z in x) == set(z["donor"] for z in qc)
for r in x:
    (k,) = [z for z in qc if z["donor"] == r["donor"]]
    assert int(r["cells"]) == int(k["eligible"]) and k["arm"] == (
        "case" if r["source"] == "Sepsis" else "control"
    )
    assert int(k["kept"]) == sum(int(z["cells"]) for z in meta if z["donor"] == r["donor"])
for z in s + comp:
    if z["status"] == "ok":
        assert 0 <= float(z["p"]) <= float(z["fdr"]) + 1e-10 <= 1.00000001
        assert float(z["lo"]) <= float(z["effect"]) <= float(z["hi"])
assert len(s) == sum(z["status"] == "ok" for z in tests)


def quality(tab):
    return dict(
        estimated=sum(r["status"] == "ok" for r in tab),
        bh05=sum(r["status"] == "ok" and float(r["fdr"]) < 0.05 for r in tab),
    )


obj = dict(
    qc="PASS",
    secondary_only=True,
    include_in_main_totals=False,
    eligible_donor_codes=33,
    available_libraries=35,
    selected_libraries=len(x),
    source_conflicts=23,
    measures=dict(
        gene_tests=sum(int(t["n_test"]) for t in tests),
        gene_bh05=sum(int(t["n_up"]) + int(t["n_down"]) for t in tests),
        composition=quality(comp),
        panel=quality(s),
    ),
    counts=q,
)
z = here / "ordinal001"
f = tsv(z / "donors.tsv")
assert collections.Counter(r["arm"] for r in f) == {"case": 13, "control": 10}
assert {r["donor"] for r in f} == {r["donor"] for r in x if r["code_order"] in ["Ha001E", "Ja001E"]}
hits = tsv(z / "main_evidence.tsv.gz")
limits = tsv(z / "main_tests.tsv")
assert len(hits) == sum(int(t["n_test"]) for t in limits)
assert sum(float(t["fdr"]) < 0.05 for t in hits) == sum(
    int(t["n_up"]) + int(t["n_down"]) for t in limits
)
assert len({(r["lineage"], r["feature"]) for r in hits}) == len(hits)
obj["ordinal001"] = dict(
    case=13,
    control=10,
    included_in_33=True,
    gene_tests=len(hits),
    panel=quality(tsv(z / "state.tsv")),
    composition=quality(tsv(z / "main_composition.tsv")),
)
obj["source_sha256"] = q["sha256"]
obj["subsets"] = []
for v in ("MonoMac", "T"):
    for label, folder, name in [
        ("one_available_per_donor", out, "composition.tsv"),
        ("code_001_only", z, "main_composition.tsv"),
    ]:
        for kind, table in [("capture_percentage_points", name), ("panel_score", "state.tsv")]:
            (r,) = [
                i
                for i in tsv(folder / table)
                if i["lineage"] == v and i.get("scope", "broad") == "broad"
            ]
            obj["subsets"].append(
                dict(
                    lineage=v,
                    subset=label,
                    measure=kind,
                    **{a: float(r[a]) for a in ["effect", "lo", "hi", "p", "fdr"]},
                )
            )
(here / "verification.json").write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n")
print("Secondary subset checks PASS")
