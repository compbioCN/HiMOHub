"""Rank candidate evidence for inspection. No trained classifier or causal inference."""

from base import *
from collections import Counter, defaultdict


def build(c):
    summary = []
    details = []
    labels = {r["disease_id"]: r["disease"] for r in rows(T / "diseases.tsv")}
    for g in candidates():

        def allq(sql):
            return list(c.execute(sql, (g,)))

        comp = allq("select * from evidence where gene=?")
        tr = c.execute("select *from transfer where gene=?", (g,)).fetchone()
        sh = [r["lineage"] for r in allq("select *from shared where gene=?and holm<.05")]
        ib = allq("select *from ibd_check where gene=?and bh<.05")
        col = allq(
            "select trait,model,max(h4) as best from coloc where gene=? COLLATE NOCASE and candidate=1 group by 1,2"
        )
        gw = allq(
            "select v.*,t.disease_id from gwas v join traits t using(project) where gene=? COLLATE NOCASE"
        )
        bydx = defaultdict(list)
        for r in comp:
            if r["disease_id"] in labels:
                bydx[r["disease_id"]].append(r)
        same = 0
        for dx, xs in sorted(bydx.items()):

            def ids(fdr, typ):
                return {r["project"] for r in xs if (not fdr or r["fdr"] < 0.05) and typ(r)}

            filters = dict(
                bulk=lambda r: r["modality"] in ("array", "bulk_RNA")
                and r["role"] not in ("sensitivity", "longitudinal"),
                cell=lambda r: r["category"] == "single"
                and r["role"] != "mixed_only"
                and r["lineage"]
                not in ("Other", "All_captured", "Immune_aggregate", "Myeloid_mixed"),
                spatial=lambda r: r["modality"] == "spatial_RNA",
                protein=lambda r: r["modality"]
                in ("Olink", "MS_LFQ", "MS_SRM", "MS_proteome", "SomaScan"),
                cpg=lambda r: r["modality"] == "DNA_methylation",
            )
            fields = {}
            hits = []
            for mod, fn in filters.items():
                tested = ids(False, fn)
                sig = ids(True, fn)
                fields[mod + "_tested"] = len(tested)
                fields[mod + "_hit"] = len(sig)
                if sig:
                    hits.append(mod)
            positive = {
                r["project"] for r in gw if dx in r["disease_id"].split("|") and r["p_min"] < 5e-8
            }
            shared = max(
                [r["best"] for r in col if (dx, r["trait"]) in [("02.01", "CD"), ("02.02", "UC")]],
                default=None,
            )
            if len(hits) >= 2:
                same += 1
            details.append(
                dict(
                    gene=g,
                    disease_id=dx,
                    disease=labels[dx],
                    layers=len(hits),
                    labels="|".join(hits),
                    **fields,
                    windows=len(positive),
                    coloc_max=shared,
                )
            )
        nproj = len({r["project"] for r in comp})
        summary.append(
            dict(
                gene=g,
                n_project=nproj,
                n_disease=len(bydx),
                multi_dx=same,
                shared_lineages="|".join(sh),
                n_shared=len(sh),
                transfer_bh=tr["bh"] if tr else None,
                positive=tr["positive"] if tr else None,
                opposite=tr["opposite"] if tr else None,
                ibd_pairs=len(ib),
                max_h4=max([r["best"] for r in col], default=None),
                gwas_tested=len(gw),
                gwas_hit=sum(r["p_min"] < 5e-8 for r in gw),
                non_rna=sum(
                    r["modality"] in ("Olink", "MS_LFQ", "MS_SRM", "MS_proteome", "SomaScan")
                    and r["fdr"] < 0.05
                    for r in comp
                ),
            )
        )
    for x in summary:
        parts = [
            x["n_shared"] > 0,
            x["transfer_bh"] is not None and x["transfer_bh"] < 0.05,
            x["multi_dx"] > 0,
            x["max_h4"] is not None and x["max_h4"] >= 0.8,
        ]
        x["signals"] = sum(parts)
        x["criteria"] = "|".join(
            v for v, k in zip(("single", "new_bulk", "multimodal", "IBD_coloc"), parts) if k
        )
    summary.sort(key=lambda x: (-x["signals"], -x["n_shared"], -x["multi_dx"], x["gene"]))
    write("analysis/priority.tsv", summary)
    write("analysis/gene_disease.tsv", details)
    print("rank", [(r["gene"], r["signals"]) for r in summary[:7]], flush=True)
