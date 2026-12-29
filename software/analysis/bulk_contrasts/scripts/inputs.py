"""Validate frozen sources used for bulk comparison, including the earlier normalized objects."""

from shared import *

p2map = {x["file_id"]: x["sha256"] for x in rd(P2 / "design/sources.tsv")}
report = []
a = list(rd("atlas/staged.tsv"))
b = list(rd("atlas/rebuilt.tsv"))
assert len(a) == 472 and len(b) == 3 and len({x["file_id"] for x in a + b}) == 475
for x in a + b:
    key = x["file_id"]
    exp = x["expected"] or p2map[key]
    assert x["sha256"] == exp, (key, exp)
    report.append(
        dict(
            kind="derived" if x in b else "archived",
            name=x["name"],
            expected=exp,
            observed=x["sha256"],
            status="PASS",
        )
    )
assert {x["file_id"] for x in a if not x["expected"]} == p2map.keys()
hashes = {
    r.split("  ", 1)[1]: r.split("  ", 1)[0]
    for r in (P2 / "SHA256SUMS").read_text().splitlines()
    if "  " in r
}
for r in rd(P2 / "design/analyses.tsv"):
    name = "results/" + r["job"] + "/normalized.rds"
    sha = hashs(P2 / name)
    assert sha == hashes[name], name
    report.append(
        dict(kind="normalized_rds", name=name, expected=hashes[name], observed=sha, status="PASS")
    )
assert len(report) == 493
save("report/inputs.tsv", report)
print(Counter(t["kind"] for t in report))
