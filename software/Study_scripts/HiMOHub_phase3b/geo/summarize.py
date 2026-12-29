from agg import *


def tsv(file):
    with (gzip.open if str(file).endswith(".gz") else open)(file, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(directory):
    folder = here / directory
    stats = []
    keys = {}
    types = collections.Counter()
    seen = set()
    inputs = {}
    projects = set()
    libs = {}
    labs = collections.Counter()
    for p in sorted(folder.glob("*/summary.tsv")):
        job = p.parent.name
        (rec,) = tsv(p)
        assert rec["job"] == job
        qc = tsv(p.with_name("qc.tsv"))
        samples = tsv(p.with_name("pseudobulk.tsv"))
        labels = tsv(p.with_name("cell_types.tsv"))
        features = tsv(p.with_name("features.tsv.gz"))
        pr = rec["source"]
        projects.add(pr)
        A = sp.load_npz(p.with_name("counts.npz"))
        assert len(set(r["ensembl"] for r in features)) == len(features)
        assert A.shape == (len(samples), len(features)) and int(rec["genes"]) == A.shape[1]
        assert np.array_equal(A.sum(axis=1).A1, [int(r["umi"]) for r in samples])
        assert A.sum() == int(rec["total_umi"]) and int(rec["kept"]) == sum(
            int(r["cells"]) for r in samples
        )
        assert len({(r["donor"], r["lineage"]) for r in samples}) == len(samples)
        assert (
            sum(int(r["kept"]) for r in qc)
            == sum(int(r["kept"]) for r in labels)
            == int(rec["kept"])
        )
        assert (
            sum(int(r["before"]) for r in labels)
            == sum(int(r["after_doublet"]) for r in qc)
            == int(rec["after_doublet"])
        )
        assert len(set(r["donor"] for r in qc)) == len(qc) == int(rec["donors"])
        assert sum(int(r["eligible"]) for r in qc) == int(rec["eligible"])
        for r in tsv(p.with_name("inputs.tsv")):
            if r["file_id"] in inputs:
                assert inputs[r["file_id"]] == r
            inputs[r["file_id"]] = r
        for r in tsv(p.with_name("libraries.tsv")):
            if r["file_id"] in libs:
                assert libs[r["file_id"]] == r
            libs[r["file_id"]] = r
        for arm in ["case", "control"]:
            group = [r for r in qc if r["arm"] == arm]
            rec[arm + "_input"] = len(group)
            rec[arm + "_pass"] = sum(int(r["kept"]) >= 100 for r in group)
            rec[arm + "_cells"] = sum(int(r["kept"]) for r in group if int(r["kept"]) >= 100)
            for r in group:
                k = (pr, r["donor"])
                pos = [i for i, u in enumerate(samples) if u["donor"] == k[1]]
                sig = hashlib.sha256(A[pos].toarray().tobytes()).hexdigest()
                data = dict(qc=r, sig=sig, suspension=rec["suspension"])
                if k in keys:
                    assert (
                        keys[k] == data
                        and arm == "control"
                        and pr in ["GEO/GSE136831", "GEO/GSE268626", "GEO/GSE342773"]
                    )
                keys[k] = data
        for r in labels:
            k = pr, r["donor"], r["cell_type"]
            if k not in seen:
                types[pr, r["cell_type"], r["lineage"]] += int(r["kept"])
            seen.add(k)
        stats.append(rec)
        print(
            job,
            rec["case_pass"],
            rec["control_pass"],
            int(rec["case_cells"]) + int(rec["control_cells"]),
        )
    tab(folder / "summary.tsv", stats)
    tab(folder / "sources.tsv", list(inputs.values()))
    tab(folder / "libraries.tsv", list(libs.values()))
    tab(
        folder / "cell_types.tsv",
        [
            dict(project=pr, cell_type=t, lineage=l, kept=k)
            for (pr, t, l), k in sorted(types.items())
        ],
    )
    # Denominators for formal analyses only, pooled descriptive entries may represent separate visits.
    if directory == "analysis":
        ans = dict(
            projects=len(projects),
            groupings=len(stats),
            disease_codes=len(set(r["disease_id"] for r in stats)),
            inputs=len(inputs),
            matrices=len(libs),
            unit="project-specific donor code",
        )
        for mode in ["cell", "nucleus", "total"]:
            allq = [k["qc"] for k in keys.values() if mode == "total" or k["suspension"] == mode]
            eligible = [q for q in allq if int(q["kept"]) >= 100]
            ans[mode] = dict(
                eligible=sum(int(r["eligible"]) for r in allq),
                after_multiplets=sum(int(r["after_doublet"]) for r in allq),
                kept=sum(int(r["kept"]) for r in allq),
                final=sum(int(r["kept"]) for r in eligible),
                donors_in=len(allq),
                donors_pass=len(eligible),
            )
        ans["shared_controls_reused"] = sum(int(r["donors"]) for r in stats) - len(keys)
        ans["qc"] = "PASS"
        print(ans)
        (folder / "audit.json").write_text(json.dumps(ans, indent=2) + "\n")


if __name__ == "__main__":
    for d in sys.argv[1:]:
        run(d)
