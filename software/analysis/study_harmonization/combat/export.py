from summarize import *
import math


def combine():
    stats = tsv(out / "summary.tsv")
    gene_set = {r["symbol"] for r in tsv(here / "scripts/frozen_panel.tsv")} | {"PRKAA2", "FGF13"}
    tests = []
    props = []
    markers = []
    n = 0
    for rec in stats:
        job = rec["job"]
        p = out / job
        cc = tsv(p / "main_composition.tsv")
        tt = tsv(p / "main_tests.tsv")
        assert all(r["job"] == job for r in cc + tt)
        tests += tt
        props += cc
        ctr = collections.Counter()
        up = collections.Counter()
        dn = collections.Counter()
        if any(r["status"] == "ok" for r in tt):
            with gzip.open(p / "main_evidence.tsv.gz", "rt") as fl:
                for r in csv.DictReader(fl, delimiter="\t"):
                    assert r["job"] == job and 0 <= float(r["fdr"]) <= 1 and 0 <= float(r["p"]) <= 1
                    assert (
                        float(r["lo"]) <= float(r["effect"]) <= float(r["hi"])
                        and float(r["se"]) > 0
                    )
                    ctr[r["lineage"]] += 1
                    n += 1
                    if float(r["fdr"]) < 0.05:
                        (up if float(r["effect"]) > 0 else dn)[r["lineage"]] += 1
                    if r["symbol"] in gene_set:
                        markers.append(r)
        for r in tt:
            k = r["lineage"]
            assert [int(r[l]) for l in ("n_test", "n_up", "n_down")] == [ctr[k], up[k], dn[k]]
    tab(out / "tests.tsv", tests)
    tab(out / "composition.tsv", props)
    tab(out / "markers.tsv", markers)
    print(
        "Export",
        n,
        "DE rows",
        len(markers),
        "panel hits",
        len(tests),
        "tests",
        len(props),
        "composition",
    )


if __name__ == "__main__":
    combine()
