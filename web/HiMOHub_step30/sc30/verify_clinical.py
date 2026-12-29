"""Reconcile cohort totals, deterministic preview vectors and anonymous clinical groups."""

from pathlib import Path
import csv, json, numpy as np
import sc_service30 as s


def write(records):
    with open("qc_coverage.final.tsv", "w") as f:
        out = csv.DictWriter(f, fieldnames=records[0], delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(records)


def items():
    data = list(csv.DictReader(open("qc_coverage.tsv"), delimiter="\t"))
    for i, r in enumerate(data):
        r["median_mt_percent"] = s.AUDIT[i]["median_mt_percent"]
        r["mt_missing"] = s.AUDIT[i]["mt_missing"]
    return data


from collections import Counter

summary = Counter()
for i, m in enumerate(s.AUDIT):
    d = s.query(dict(view="donorinfo", id=i))
    for k, grp in d["fields"].items():
        assert sum(x["n"] for x in grp) == m["profiles"]
        summary[k] += 1
        if k in ["donor", "sample", "sex"]:
            ng = sum(x["n"] for x in grp if x["label"] not in ("Not linked", "Not reported"))
            assert ng == m["linked" if k == "donor" else k + "_profiles"]
        if i in [0, 25, 81, 85, 137, 175, 180]:
            a = s.query(dict(view="donormap", id=i, group=k, gene="S100A8"))
            b = s.base.query(dict(view="map", id=i, group="lineage", gene="S100A8"))
            for key in ["x", "y", "shown", "values", "n", "measured"]:
                assert a[key] == b[key]
            assert len(a["group"]) == a["shown"]
            assert max(a["group"]) < len(a["counts"])
            assert a["counts"] == [x["n"] for x in grp]
            json.dumps(a, allow_nan=False)
    if i in (0, 81, 137, 180):
        content = s.download(dict(view="cells", id=i))[-1]
        import io

        rows = list(csv.DictReader(io.StringIO(b"".join(content).decode()), delimiter="\t"))
        assert len(rows) == m["profiles"]
        assert len({x["sample_group"] for x in rows if x["sample_group"] != "NA"}) == m["samples"]
        assert len({x["donor_group"] for x in rows if x["donor_group"] != "NA"}) == m["donor_codes"]
        assert sum(x["sex"] != "NA" for x in rows) == m["sex_profiles"]
print(summary)
write(items())
