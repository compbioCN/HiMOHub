"""Map count and abundance evidence by symbol; conservative minimum-number tests."""

from common import *

out = []
links = []
models = []


def scan(meta, layer, genes, expert, usable=True):
    model = meta["model"]
    assert not any(z["model"] == model for z in models)
    symbols = set(genes)
    # gene level minimum-p Bonferroni across unambiguous single-gene probes
    for g in sorted(symbols & G):
        n, key, b, p, q, pb, qb = genes[g]
        links.append(
            dict(
                model=model,
                gene=g,
                features=n,
                representative=key,
                estimate=b,
                feature_p=p,
                feature_q=q,
                bonf_gene_p=pb,
                within_model_gene_q=qb,
            )
        )
    hits = {g for g in symbols if genes[g][6] < 0.05}
    rate = len(hits) / len(symbols) if symbols else ""
    broad = int(bool(rate and rate > 0.1))
    models.append(
        dict(
            **meta,
            layer=layer,
            eligible_class=int(usable),
            note=expert,
            n_unique=len(symbols),
            n_significant=len(hits),
            high_global_fraction=broad,
        )
    )
    for program, members in programs.items():
        v = sorted(symbols & set(members), key=lambda g: (genes[g][5], g))
        n = len(v)
        enough = usable and n >= math.ceil(0.8 * len(members))
        k = len(hits & set(v))
        x = [genes[g][5] for g in v]
        p3 = min(1, x[2] * (n - 2)) if enough else ""
        partial = usable and n >= math.ceil(0.25 * len(members))
        pp = min(1, x[2] * (n - 2)) if partial else ""
        ph = hypergeom.sf(k - 1, len(symbols), len(hits), n) if partial else ""
        out.append(
            dict(
                model=model,
                layer=layer,
                program=program,
                n_mapped=n,
                n_panel=len(members),
                eligible=int(enough),
                n_gene_q05=k,
                strongest3="|".join(v[:3]),
                gene_q05="|".join(sorted(hits & set(v))),
                pc3=p3,
                pc3_partial=pp,
                nominal_overrep=ph,
            )
        )


def collapse(rows0):
    allg = group(
        [r for r in rows0 if r["gene"] and r["gene"] in ss and r["p"] not in ("", "NA", None)],
        "gene",
    )
    g = {}
    for gene, a in allg.items():
        z = min(a, key=lambda x: (float(x["p"]), x["feature"]))
        g[gene] = [
            len(a),
            z["feature"],
            float(z["effect"]),
            float(z["p"]),
            z["fdr"],
            min(1, float(z["p"]) * len(a)),
            1,
        ]
    if g:
        for v, q in zip(g.values(), bh([x[5] for x in g.values()])):
            v[6] = q
    return g


for i, z in phase.items():
    x = list(map(dict, db.execute("select * from measurement where id=?", (i,))))
    layer = "spatial" if z["modality"] == "spatial_RNA" else "protein"
    scan(
        dict(
            model="P" + str(i),
            contrast=z["contrast"],
            project=z["project"],
            disease_id=z["disease_id"],
            modality=z["modality"],
            tissue=z["tissue"],
            comparison=z["contrast"],
            n1=z["n1"],
            n0=z["n0"],
            unit=z["unit"],
            scale=z["scale"],
        ),
        layer,
        collapse(x),
        z["notes"] or "",
        z["modality"] not in ("flow", "CyTOF"),
    )
mapped = {z["assay"]: z["gene"] for z in rows(S / "bridge/serum_identity.tsv") if z["gene"]}
for path in [
    D / "spatial/evidence.tsv.gz",
    D / "protein/evidence.tsv.gz",
    D / "protein/extra.tsv.gz",
]:
    for tag, x in group(rows(path), "contrast").items():
        z = d34[tag]
        mode = z["modality"]
        if tag.startswith("IBDome"):
            for v in x:
                assay, uid, g = v["feature"].split("|")
                v["gene"] = mapped.get(assay, "")
        layer = "spatial" if mode.startswith("spatial") else "protein"
        use = mode in (
            "spatial_RNA",
            "Olink",
            "MS_proteome",
            "fecal_metaproteome",
        ) and not tag.startswith("MAS_")
        scan(
            dict(
                model="S" + z["id"],
                **{
                    k: z[k]
                    for k in (
                        "contrast",
                        "project",
                        "disease_id",
                        "modality",
                        "tissue",
                        "comparison",
                        "n1",
                        "n0",
                        "unit",
                        "scale",
                    )
                },
            ),
            layer,
            collapse(x),
            z["tier"] + " " + z["notes"],
            use,
        )
print("Protein and spatial", len(models), flush=True)
for block in ("methyl", "more_methyl"):
    for z in rows(D / block / "summary.tsv"):
        path = Path(os.environ["MM_CACHE"]) / (z["contrast"] + ".tsv.gz")
        g = {}
        with gzip.open(path, "rt") as f:
            assert next(f).startswith("gene\tn\tprobe")
            for row in f:
                a, n, k, b, p, q, gb, gq = row.split("\t")
                g[a] = [int(n), k, float(b), float(p), float(q), float(gb), float(gq)]
        scan(
            dict(
                model="M" + z["contrast"],
                contrast=z["contrast"],
                project=z["project"],
                disease_id=z["disease_id"],
                modality="DNA_methylation",
                tissue=z["tissue"],
                comparison=z["case_label"] + " vs " + z["ref_label"],
                n1=z["n1"],
                n0=z["n0"],
                unit="pair" if "pair" in z["adjust"] else "GSM",
                scale=z["scale"],
            ),
            "methyl",
            g,
            "unambiguous probe, exact gene association only. " + z["adjust"],
        )
assert len(out) == len(models) * len(programs)
for k, a in group(out, "layer").items():
    adjust(a, "pc3", "pc3_q")
    adjust(a, "pc3_partial", "pc3_partial_q")
    adjust(a, "nominal_overrep", "overrep_q")
    print(
        k,
        len(a),
        sum(x["eligible"] for x in a),
        sum(x["pc3_q"] != "" and x["pc3_q"] < 0.05 for x in a),
    )
write("models", models)
write("projection", out)
save(dest / "genes.tsv.gz", links)
