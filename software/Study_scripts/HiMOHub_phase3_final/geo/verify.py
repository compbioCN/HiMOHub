from summarize import *


def main():
    jobs = tsv(out / "summary.tsv")
    ts = tsv(out / "tests.tsv")
    comp = tsv(out / "composition.tsv")
    st = tsv(out / "state.tsv")
    registry = tsv(here / "registry.tsv")
    assert len({r["project"] for r in registry}) == len(registry) == 252
    for j in jobs:
        name = j["job"]
        xx = [r for r in ts if r["job"] == name and r["status"] == "ok"]
        assert len(xx) and (out / name / "main_evidence.tsv.gz").is_file()
        for r in xx:
            assert min(int(r[k]) for k in ["n1", "n0"]) >= 3
        assert all(
            int(r["cells"]) < 100000 or r["project"] == "GEO/GSE296117"
            for r in tsv(out / name / "libraries.tsv")
        )
    assert {(r["job"], r["lineage"]) for r in st} == {
        (r["job"], r["lineage"])
        for r in ts
        if r["status"] == "ok" and r["lineage"] != "All_captured"
    }
    assert all(r["lineage"] != "All_captured" for r in comp)
    assert not list((here / "descriptive").glob("*/main_*"))
    assert len(tsv(here / "exact_duplicates.tsv")) == 14
    for row in csv.DictReader(open("contrasts.tsv"), delimiter="\t"):
        (a,) = tsv(here / row["mode"] / row["job"] / "summary.tsv")
        assert a["selection"] == row["note"], row["job"]
    q = json.loads((out / "audit.json").read_text())
    q.update(
        de_rows=sum(int(r["n_test"]) for r in ts),
        de_fdr05=sum(int(r["n_up"]) + int(r["n_down"]) for r in ts),
        lineage_tests=len(ts),
        lineage_success=sum(r["status"] == "ok" for r in ts),
        registry=collections.Counter(r["status"] for r in registry),
    )
    for name, z in [("state", st), ("composition", comp)]:
        q[name] = dict(
            rows=len(z),
            tested=sum(r["status"] == "ok" for r in z),
            fdr05=sum(float(r["fdr"]) < 0.05 for r in z if r["fdr"]),
        )
    (here / "verification.json").write_text(json.dumps(q, indent=2) + "\n")
    print(q)


if __name__ == "__main__":
    main()
