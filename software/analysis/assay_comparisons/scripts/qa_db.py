from base import *

c = db(Path("assay_comparisons.sqlite"))
q = c.execute
t = {r["contrast"]: r for r in rows("report/models.tsv")}
assert len(t) == 478 == q("select count(*)from comparison").fetchone()[0]
metric = {}
for k, s in [
    (
        "methyl",
        'select comparison,count(*),sum(fdr<0.05),sum(length(probe)<>10 or typeof(p)!="real" or typeof(fdr)!="real" or se<0) from methyl_test group by comparison',
    ),
    (
        "rest",
        'select c.contrast,count(*),sum(fdr<0.05),sum(typeof(p)!="real" or typeof(fdr)!="real" or se<0)from measurement m join comparison c using(id)group by m.id',
    ),
]:
    n = 0
    a = 0
    for name, tests, sig, bad in q(s):
        r = t.pop(name)
        assert int(r["tests"]) == tests and int(r["significant"]) == sig and bad == 0, (
            r["contrast"],
            tests,
            sig,
            bad,
        )
        n += tests
        a += 1
    print(k, n, a, flush=True)
    metric[k] = [a, n]
assert not t
assert q("select count(*)from qtl").fetchone()[0] == 6578750
assert q("select count(*)from lead").fetchone()[0] == 778605
assert all(
    int(r["tested"]) == int(r["same_variant"]) == int(r["same_p"]) == int(r["same_variant_effect"])
    for r in rows("genetics/lead_audit.tsv")
)
assert q("pragma quick_check").fetchone()[0] == "ok"
metric["quick_check"] = "ok"
Path("report/database_QA.json").write_text(json.dumps(metric, indent=2))
