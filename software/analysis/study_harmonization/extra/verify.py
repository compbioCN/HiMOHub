from summarize import *


def main():
    jobs = tsv(out / "summary.tsv")
    ts = tsv(out / "tests.tsv")
    comp = tsv(out / "composition.tsv")
    st = tsv(out / "state.tsv")
    registry = tsv(here / "registry.tsv")
    assert len({r["project"] for r in registry}) == len(registry) == 64
    for j in jobs:
        name = j["job"]
        xx = [r for r in ts if r["job"] == name and r["status"] == "ok"]
        assert len(xx) and (out / name / "main_evidence.tsv.gz").is_file()
        for r in xx:
            assert min(int(r[k]) for k in ["n1", "n0"]) >= 3
    assert {(r["job"], r["lineage"]) for r in st} == {
        (r["job"], r["lineage"])
        for r in ts
        if r["status"] == "ok" and r["lineage"] != "All_captured"
    }
    assert all(r["lineage"] != "All_captured" for r in comp)
    assert not list((here / "descriptive").glob("*/main_*"))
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
    assert len(tsv(here / "archive_failures.tsv")) == 2
    assert not (
        {r["file_id"] for r in tsv(here / "archive_failures.tsv")}
        & {r["file_id"] for r in tsv(out / "sources.tsv")}
    )
    assert len(jobs) == 12 and len(set(r["source"] for r in jobs)) == 8
    q["adt"] = {}
    for name, matched in [("skin", ["AD_skin_CITE", "PSO_skin_CITE"]), ("ssc", ["SSc_CITE_blood"])]:
        tags = tsv(here / "adt" / (name + "_counts.tsv"))
        fts = tsv(here / "adt" / (name + "_features.tsv"))
        assert all(int(r["adt_umi"]) == sum(int(r[k["id"]]) for k in fts) for r in tags)
        z = {(r["donor"], r["lineage"]): int(r["cells"]) for r in tags}
        rna = {
            (r["donor"], r["lineage"]): int(r["cells"])
            for title in matched
            for r in tsv(out / title / "pseudobulk.tsv")
        }
        assert z == rna and len(z) == len(tags)
        q["adt"][name] = dict(
            cells=sum(z.values()),
            antibodies=len(fts),
            rows=len(z),
            subject_codes=len({i for i, j in z}),
        )
    adt = tsv(here / "adt/effects.tsv")
    q["adt"]["tests"] = len(adt)
    q["adt"]["local_hits"] = sum(float(r["fdr"]) < 0.05 for r in adt)
    q["adt"]["global_hits"] = sum(float(r["global_fdr"]) < 0.05 for r in adt)
    assert len(adt) == 397 and all(
        0 <= float(r["fdr"]) <= 1 and 0 <= float(r["global_fdr"]) <= 1 for r in adt
    )
    (here / "verification.json").write_text(json.dumps(q, indent=2) + "\n")
    print(q)


if __name__ == "__main__":
    main()
