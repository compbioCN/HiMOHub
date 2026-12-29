from base import *
from evidence import lookup
import sqlite3


def table(s):
    return list(read("atlas/" + s + ".tsv"))


check = sqlite3.connect((here / "program_transfer.sqlite").as_uri() + "?mode=ro", uri=True)


def scalar(s):
    return check.execute(s).fetchone()[0]


assert scalar("PRAGMA integrity_check") == "ok"
stats = {}
for name, path, n, d in check.execute("SELECT * FROM catalog"):
    assert sha(path) == d and scalar('SELECT COUNT(*) FROM "' + name + '"') == n
stats.update(
    tables=scalar("SELECT COUNT(*) FROM catalog"), rows=scalar("SELECT SUM(n) FROM catalog")
)
r = table("programs")
assert Counter(p["program"][:2] for p in r) == {"IM": 20, "IR": 19, "BM": 14}
assert (
    len(table("runs")) == 550 and len(table("nodes")) == 275 and len(table("disjoint_runs")) == 400
)
for p in r:
    assert (
        float(p["min_seed"]) >= 0.85 and float(p["median_boot"]) >= 0.65 and int(p["n_ranks"]) >= 3
    )
    assert p["top30"].split("|") == [
        x[0]
        for x in check.execute(
            "SELECT gene FROM top_genes WHERE program=? ORDER BY position", (p["program"],)
        )
    ]
assert len(set(x["gene"] for x in table("background"))) == 13639
assert sum(int(x["repeat_70pct"]) for x in table("disjoint")) == 5
assert (
    sum(x["program"].startswith("IM_") and bool(x["reference_match"]) for x in table("annotations"))
    == 18
)
assert scalar("SELECT count(*) FROM reference_sc_studies WHERE main=1") == 11
assert scalar("SELECT count(*) FROM reference_sc_models") == 78
assert (
    scalar(
        "SELECT count(*) FROM reference_bulk_models WHERE design='case_ref' AND reference_class='explicit_healthy'"
    )
    == 263
)
u = [x for x in read("reference/sc_units.tsv.gz") if x["lineage"] in LINS]
assert Counter(x[2] for x in {(r["contrast"], r["donor"], r["arm"]) for r in u}) == {
    "case": 287,
    "control": 333,
}
assert sum(int(x["cells"]) for x in u) == 1422388
assert len({x["id"] for x in u}) == 36 and len(main) == 44
stats.update(primary_donors=620, cells_four_lineages=1422388)
v = group(read("atlas/scores.tsv.gz"), "program", "id")
fx = table("effects")
assert len(fx) == len(v) == 577 == scalar("SELECT COUNT(*) FROM v_effect")
for q in fx:
    w = v[q["program"], q["id"]]
    assert len(w) == len(set(y["donor"] for y in w)) == int(q["n1"]) + int(q["n0"])
    assert np.isclose(
        np.mean([float(a["score"]) for a in w if a["arm"] == "case"]), float(q["mean1"])
    )
    assert np.isclose(
        np.mean([float(a["score"]) for a in w if a["arm"] == "control"]), float(q["mean0"])
    )
    if q["scope"] == "external":
        assert (
            q["program"].startswith("BM_")
            and q["contrast"] != "SLE_blood"
            or not q["program"].startswith("BM_")
            and not q["contrast"].startswith("CD_")
        )
assert not [a for a in table("recurrence") if float(a["q"]) < 0.05]
assert len(table("pair_recurrence")) == 70
pair = "BM_T_04__BM_MonoMac_01"
pr = lookup("pair", pair)
assert (
    len(pr["by_study"]) == 9
    and sum(a["n"] for a in pr["by_study"]) == 403
    and min(a["exclusive_cor"] for a in pr["by_study"]) > 0
)
assert len(table("ifn_donors")) == 403
assert all(
    len(lookup("program", k)["genes"]) == 30
    for (k,) in check.execute("SELECT DISTINCT program FROM top_genes")
)
assert (
    len(lookup("gene", "DUOX2")["programs"]) == 2
    and lookup("gene", "ROBO2")["sc"]
    and lookup("disease", "02.01")["bulk"]
    and lookup("program", "SK1")["reference_switch"]
)
for key in ["disease", "program", "pair", "gene"]:
    for query in ["ZZZNOTAGENE", "' OR 1=1 --"]:
        assert lookup(key, query)["status"] == "no_match"
assert (
    all(z["pass"] == "TRUE" for z in read("report/independent_R.tsv"))
    and len(list(read("report/independent_R.tsv"))) == 26
)
assert json.loads(Path("skin/qa.json").read_text())["status"] == "PASS"
assert json.loads(Path("epithelium/verification.json").read_text())["status"] == "passed"
assert len(list(read("report/recomputed.tsv"))) == len(list(atlas.glob("*.tsv*")))
for file in (Path("report/recomputed.tsv"), Path("report/independent_R.tsv")):
    assert file.exists()
stats.update(
    status="PASS",
    programs=len(r),
    skin_programs=4,
    model_effects=len(fx),
    external_effects=sum(x["scope"] == "external" for x in fx),
    scores=sum(map(len, v.values())),
    recomputed=len(list(read("report/recomputed.tsv"))),
    R_checks=26,
)
Path("report/QA.json").write_text(json.dumps(stats, indent=2) + "\n")
print(stats)
