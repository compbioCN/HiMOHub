"""Validate complete fit tables. Build portal indexes, machine-readable coverage and exports."""

from prepare import *
import zipfile


def export():
    raw = json.loads((D / "plans.json").read_text())
    contrasts = raw["contrasts"]
    look = {c["key"]: c for cs in contrasts.values() for c in cs}
    fit = pd.read_table(D / "extra_de.tsv", keep_default_na=False)
    assert set(fit.key) == set(pd.read_table(D / "extra_models.tsv").key)
    old = json.loads((P / "differential/catalog.json").read_text())["projects"]
    for row in json.loads((B / "clinical/additional.json").read_text())["projects"]:
        old[str(row["id"])].update(row)
    out = dict(projects={}, models=[], abundance=raw["abundance"])
    parts = []
    models = out["models"]
    summary = []
    coverage = list(table("clinical_groups/audit/coverage.tsv"))
    for r in fit.itertuples(index=False):
        if not r.genes:
            continue
        c = look[r.cid]
        assert c["paired"] == bool(r.paired) and min(r.n_case, r.n_ref) >= (5 if r.paired else 3)
        assert not r.paired or r.n_case == r.n_ref
        t = pd.read_table(
            D / "tests" / (r.key + ".de.tsv.gz"), quoting=csv.QUOTE_NONE, keep_default_na=False
        )
        assert (
            len(t) == r.genes
            and t.gene.is_unique
            and np.isfinite(t.drop(columns="gene").to_numpy()).all()
        )
        assert ((t["CI.L"] <= t.logFC) & (t.logFC <= t["CI.R"])).all()
        assert np.allclose(
            st.false_discovery_control(t["P.Value"]), t["adj.P.Val"], rtol=1e-8, atol=1e-250
        )
        assert (t["adj.P.Val"] < 0.05).sum() == r.hits
        m = dict(
            key=r.key,
            cluster=r.cluster,
            label=label(r.cluster),
            level=level(r.cluster),
            n_case=r.n_case,
            n_ref=r.n_ref,
            n_donors=r.n_case if r.paired else r.n_case + r.n_ref,
            genes=r.genes,
            hits=r.hits,
            profiles=r.profiles,
            small=min(r.n_case, r.n_ref) < 5,
            adjustment="Donor fixed effects" if r.paired else "Unadjusted",
        )
        c["models"].append(m)
        parts.append(
            pd.DataFrame(
                dict(
                    gene=t.gene.str.upper(),
                    idx=len(models),
                    effect=t.logFC,
                    lo=t["CI.L"],
                    hi=t["CI.R"],
                    p=t["P.Value"],
                    q=t["adj.P.Val"],
                )
            )
        )
        i = c["id"]
        models.append(
            dict(
                project=old[str(i)]["project"],
                idx=cat["studies"][i]["idx"],
                **{
                    v: c[v]
                    for v in ["title", "case", "ref", "tissue", "mode", "source", "tier", "paired"]
                },
                **m,
            )
        )
    for key, cs in contrasts.items():
        i = int(key)
        assert not old[key]["contrasts"]
        for c in cs:
            c["models"].sort(
                key=lambda m: (
                    {"all": 0, "class": 1, "subtype": 2}[m["level"]],
                    -m["n_donors"],
                    m["label"],
                )
            )
            assert c["models"][0]["level"] == "all"
            props = out["abundance"][c["key"]]
            assert np.allclose(
                st.false_discovery_control([r["p"] for r in props]), [r["q"] for r in props]
            )
        out["projects"][key] = dict(
            id=i,
            project=old[key]["project"],
            contrasts=cs,
            models=sum(len(c["models"]) for c in cs),
            genes=sum(m["genes"] for c in cs for m in c["models"]),
            proportions=sum(c["prop_n"] for c in cs),
            reason="",
            status="available",
            matched_donors=max(c["n_donors"] for c in cs),
            minimum_arm=max(min(c["n_case"], c["n_ref"]) for c in cs),
        )
    (D / "groups").mkdir(exist_ok=True)
    for i, (v, r) in enumerate(zip(coverage, reg, strict=True)):
        before = old[str(i)]
        after = out["projects"].get(str(i), before)
        assert int(v["id"]) == i and v["project"] == before["project"]
        fields = r["fields"]
        main = fields[r["default"]]
        n = len(fields["donor"]["labels"]) if "donor" in fields else int(v["donor_codes"])
        why = after["reason"]
        if not after["contrasts"]:
            if r["note"]:
                why = r["note"]
            elif not r["clinical"]:
                why = "No two documented clinical groups linked to the retained profiles."
            elif i == 186:
                why = "Three matched pairs. Precomputed paired models require five complete pairs."
            elif i == 46:
                why = "Most libraries pool several donors. Too few individually linked donors per group."
            elif i == 109:
                why = "Deposited single-nucleus multiome design differs from the archived assay label. Descriptive only."
            elif i == 143:
                why = "Pooled libraries lack individual donor assignments."
            elif not n:
                why = "No validated donor identifiers for the retained profiles."
        r.update(reason=why, abundance=bool(after["proportions"]))
        summary.append(
            dict(
                id=i,
                project=v["project"],
                profiles=int(v["profiles"]),
                grouped_before=int(v["clinical"] == "True"),
                grouped=int(r["clinical"]),
                de_before=int(bool(before["models"])),
                de=int(bool(after["models"])),
                abundance_before=int(bool(before["proportions"])),
                abundance=int(bool(after["proportions"])),
                contrasts_before=len(before["contrasts"]),
                contrasts=len(after["contrasts"]),
                models_before=before["models"],
                models=after["models"],
                gene_tests_before=before["genes"],
                gene_tests=after["genes"],
                abundance_tests_before=before["proportions"],
                abundance_tests=after["proportions"],
                donors_before=int(v["donor_codes"]),
                donors=n,
                reason=why,
            )
        )
        v.update(
            donor_codes=n,
            donor_contrasts=len(after["contrasts"]),
            abundance_tests=after["proportions"],
            gene_models=after["models"],
            clinical=r["clinical"],
            multiple=r["multiple"],
            default_split=r["default"],
            default_groups=len(main["labels"]),
            default_profiles=sum(main["totals"]),
            omitted=main["omitted"],
            healthy_field=r["healthy"],
            matched_healthy_control=r["verified"],
            available=" | ".join(
                k + ": " + str(len(t["labels"])) for k, t in fields.items() if k != "all"
            ),
            reason=why,
        )
        path = index / f"{i}.npz"
        if not path.exists():
            continue
        rows = []
        with np.load(path) as f:
            for k, t in fields.items():
                for lvl in levels:
                    z = f[k + "__" + lvl]
                    assert np.array_equal(z.sum(1), t["totals"]) and z.sum() + t["omitted"] == int(
                        v["profiles"]
                    )
                for label0, total, counts0 in zip(t["labels"], t["totals"], f[k + "__lineage"]):
                    for cell, count in zip(info(i)["fields"]["lineage"], counts0):
                        rows.append(
                            dict(
                                field=k,
                                title=t["title"],
                                role=t["role"],
                                label=label0,
                                cell_type=cell["label"],
                                count=count,
                                group_total=total,
                                percent=100 * count / total,
                                omitted=t["omitted"],
                                source=t["source"],
                            )
                        )
        save("groups/" + str(i) + ".tsv", rows)
    save("summary.tsv", summary)
    save("coverage.tsv", coverage)
    save("genes.tsv", models)
    comparisons = []
    for row in summary:
        i = str(row["id"])
        for c in out["projects"].get(i, old[i])["contrasts"]:
            comparisons.append(
                dict(
                    id=i,
                    project=row["project"],
                    contrast=c["key"],
                    added=int(i in out["projects"]),
                    case=c["case"],
                    reference=(
                        "Healthy controls"
                        if reg[int(i)]["verified"] and c["ref"] == "Study controls"
                        else c["ref"]
                    ),
                    tissue=c["tissue"],
                    modality=c["mode"],
                    paired=int(c["paired"]),
                    case_donors=c["n_case"],
                    reference_donors=c["n_ref"],
                    profiles=c["profiles"],
                    models=len(c["models"]),
                    gene_tests=sum(m["genes"] for m in c["models"]),
                    abundance_tests=c["prop_n"],
                    source=c["evidence"],
                    note=reg[int(i)]["note"],
                )
            )
    save("comparisons.tsv", comparisons)
    save(
        "abundance.tsv",
        [
            dict(id=c["id"], contrast=c["key"], case=c["case"], reference=c["ref"], **r)
            for c in look.values()
            for r in out["abundance"][c["key"]]
        ],
    )
    sums = {
        k: sum(r[k] for r in summary) for k in summary[0] if k not in ("id", "project", "reason")
    }
    sums.update(
        multiple=sum(r["multiple"] for r in reg),
        healthy=sum(bool(r["healthy"]) for r in reg),
        paired_added=sum(c["paired"] for c in look.values()),
        donor_projects=sum(r["donors"] > 0 for r in summary),
    )
    assert (
        sums["grouped_before"] == 179 and sums["de_before"] == 57 and sums["profiles"] == 23031807
    )
    print(sums, flush=True)
    (D / "stats.json").write_text(json.dumps(sums, indent=2))
    (index / "registry.json").write_text(json.dumps(reg, ensure_ascii=False))
    x = pd.concat(parts, ignore_index=True).sort_values("gene")
    genes, start = np.unique(x.gene, return_index=True)
    np.savez(
        index / "genes.npz",
        genes=genes.astype("U"),
        start=np.append(start, len(x)),
        idx=x.idx.to_numpy("i4"),
        values=x[["effect", "lo", "hi", "p", "q"]].to_numpy(),
    )
    (D / "models.json").write_text(json.dumps(out, allow_nan=False))
    with zipfile.ZipFile(D / "clinical_groups.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for file in [
            "summary.tsv",
            "coverage.tsv",
            "comparisons.tsv",
            "genes.tsv",
            "abundance.tsv",
            "eligibility.tsv",
            "sources.tsv",
            "stats.json",
            "README.md",
        ]:
            z.write(D / file, file)
        for i in range(260):
            path = D / "groups" / f"{i}.tsv"
            if path.exists():
                raw = path.read_bytes()
            else:
                with zipfile.ZipFile(B / f"visual42/{i}.zip") as oldzip:
                    raw = oldzip.read("stratified_counts.tsv")
            z.writestr("groups/" + str(i) + ".tsv", raw)
    with zipfile.ZipFile(D / "clinical_groups.zip") as z:
        assert z.testzip() is None


if __name__ == "__main__":
    export()
