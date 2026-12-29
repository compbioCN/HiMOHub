"""Update the clinical download. No raw matrices, donor IDs or model covariates are released."""

from aggregate67 import *
import zipfile, io


def textrows(path):
    with path.open() as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def tab(rows):
    out = io.StringIO()
    wr = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
    return out.getvalue()


def eligible(c):
    # Same scope as the original eligibility table, study model contrasts.
    cid = c["key"]
    index = labelmap(int(c["id"]))
    t = table(cid, False)[0]
    t["cluster"] = t.cluster.map(lambda k: index[k][0] if k in index else k)
    t = t.groupby(["cluster", "sid", "group", "donor"], as_index=False)[["n", "depth"]].sum()
    included = set(m["cluster"] for m in c["models"])
    for k, t0 in t.groupby("cluster"):
        x = t0[(t0.n >= 20) & (t0.depth >= 10000)]
        if c["paired"]:
            x = x[x.donor.isin(x.donor.value_counts().loc[lambda d: d == 2].index)]
        a = int(x.group.sum())
        b = len(x) - a
        ok = min(a, b) >= (5 if c["paired"] else 3)
        assert (k in included) == ok, (cid, k)
        yield dict(
            contrast=cid,
            cluster=k,
            n_case=a,
            n_ref=b,
            paired=int(c["paired"]),
            eligible=int(ok),
            profiles=int(x.n.sum()),
        )


def release():
    grouped = read(D / "catalog.json")
    reg = read(D46 / "index/registry.json")
    idx = read(H / "backend/index/catalog.json")["studies"]
    projects = grouped["projects"]
    summary = grouped["status"]
    ver = D.parent / "workbook/studies.tsv"
    studies = textrows(ver)
    assert (
        len(studies) == 260 and sum(int(r["gene_tests"]) for r in studies) == summary["gene_tests"]
    )
    coverage = textrows(D46 / "coverage.tsv")
    for row in coverage:
        p = projects[row["id"]]
        row.update(gene_models=p["models"], abundance_tests=p["proportions"])
    comparisons = textrows(D46 / "comparisons.tsv")
    tests = []
    estimates = []
    filters = []
    for row in comparisons:
        i = int(row["id"])
        cid = row["contrast"]
        c = next(x for x in projects[str(i)]["contrasts"] if x["key"] == cid)
        if reg[i]["verified"] and c["ref"] == "Study controls":
            c["title"] = c["title"].replace("Study controls", "Healthy controls")
            c["ref"] = row["reference"] = "Healthy controls"
        row.update(
            models=len(c["models"]),
            gene_tests=sum(m["genes"] for m in c["models"]),
            abundance_tests=c["prop_n"],
        )
        estimates.extend(
            dict(id=i, contrast=cid, case=c["case"], reference=c["ref"], **r)
            for r in grouped["abundance"][cid]
        )
        for m in c["models"]:
            tests.append(
                dict(
                    project=row["project"],
                    idx=idx[i]["idx"],
                    **{
                        f: c[f]
                        for f in [
                            "title",
                            "case",
                            "ref",
                            "tissue",
                            "mode",
                            "source",
                            "tier",
                            "paired",
                        ]
                    },
                    **m,
                )
            )
        if SRC[cid] == 46:
            filters.extend(eligible(c))
    assert len(tests) == summary["models"] and len(estimates) == summary["proportion_tests"]
    stats = read(D46 / "stats.json")
    stats.update(
        gene_tests=summary["gene_tests"],
        models=summary["models"],
        abundance_tests=summary["proportion_tests"],
    )
    note = f"""# Clinical groups and donor comparisons

The same {stats["profiles"]:,} reference atlas named cells and nuclei define all project totals.
In each study, subtypes with identical names are pooled before donor eligibility,
pseudobulk count aggregation, gene filtering, and proportion tests. A composite cluster
code joins source codes with underscores. Labels identify analysis populations.

- summary.tsv and coverage.tsv cover all 260 projects. The columns ending in _before
  retain historical counts before the clinical metadata expansion.
- comparisons.tsv describes {stats["contrasts"]} contrasts from {stats["de"]} projects.
- genes.tsv gives model metadata for {len(tests):,} populations. The portal returns
  effect sizes, confidence intervals and adjusted P values for {stats["gene_tests"]:,} genes
  counted across these fits.
- abundance.tsv reports all {len(estimates):,} proportion tests. Class proportions use
  all named profiles in the selected tissue and arm. Each subtype uses its parent class.
- eligibility.tsv documents the 40 contrasts added in the clinical metadata expansion.
- sources.tsv and groups/ contain the linkage records and group counts. Donor codes
  are project specific. A missing link does not establish a control group.

Pseudobulk expression models require at least 20 profiles and 10,000 counts per
population and donor in the tested arm. Models use shared count genes, edgeR
filterByExpr, TMM and limma-voom with donor blocking for paired comparisons.
The original primary models use their existing batch, age and sex eligibility rules.
Exploratory analyses require three donors per independent arm or five complete
pairs. Primary models require at least five donors per arm. Adjusted P values for
genes use Benjamini–Hochberg correction within each model.

Proportion tests require at least 100 profiles per donor in the denominator.
The method column identifies an HC3 linear model, a Welch test or a paired t test.
Effects and 95% confidence intervals use percentage points. The correction family
includes all eligible proportions in the same contrast.

Group counts, model metadata and tests are provided for analysis. Historical
results in the source study and manuscript retain their original populations.
"""
    dest = D / "clinical_groups.zip"
    with (
        zipfile.ZipFile(D46 / "clinical_groups.zip") as src,
        zipfile.ZipFile(dest.with_suffix(".tmp"), "w", zipfile.ZIP_DEFLATED) as out,
    ):
        out.write(ver, "summary.tsv")
        for name, rows in [
            ("coverage", coverage),
            ("comparisons", comparisons),
            ("genes", tests),
            ("abundance", estimates),
            ("eligibility", filters),
        ]:
            out.writestr(name + ".tsv", tab(rows))
        out.writestr("stats.json", json.dumps(stats, indent=2))
        out.writestr("README.md", note)
        for name in ["sources.tsv"] + [f"groups/{i}.tsv" for i in range(260)]:
            out.writestr(name, src.read(name))
    with zipfile.ZipFile(dest.with_suffix(".tmp")) as z:
        assert z.testzip() is None
    dest.with_suffix(".tmp").replace(dest)
    print(len(tests), len(estimates), len(filters))


if __name__ == "__main__":
    os.umask(0o077)
    release()
