from base import *
import zipfile, io, openpyxl, math

p = Path(os.environ["SC_CACHE"])
G = Path("genetics")
genes = set(candidates())


def ensg():
    out = collections.defaultdict(set)
    for z in [A / "analysis", B / "analysis"]:
        for f in z.glob("*/features.tsv.gz"):
            for a in rows(f):
                if a["ensembl"].startswith("ENSG") and a["symbol"]:
                    out[a["ensembl"].split(".")[0]].add(a["symbol"])
    for a in rows(G / "coordinates.tsv"):
        if a["EnsemblGeneID"].startswith("ENSG"):
            out[a["EnsemblGeneID"]] = {a["Symbol"]}
    return {a: next(iter(b)) for a, b in out.items() if len(b) == 1}


sy = ensg()
lookup = {x["leiden"]: x for x in csv.DictReader(open(p / "ef002d"))}


def coloc():
    audits = []
    for label, fid in [("main", "8365ae"), ("interaction", "a029e1")]:
        with zipfile.ZipFile(p / fid) as z:
            for fn in sorted(z.namelist()):
                n = hit = 0
                with z.open(fn) as first, gzip.open(first, "rt") as f:
                    for r in csv.DictReader(f, delimiter="\t"):
                        g = sy.get(r["phenotype_id"], "")
                        pp = [float(r["PP.H" + str(i) + ".abf"]) for i in range(5)]
                        assert 0 <= min(pp) <= max(pp) <= 1.0000001 and abs(sum(pp) - 1) < 1e-5
                        n += 1
                        hit += int(pp[4] >= 0.8)
                        s = r["condition_name"].split("__")[1]
                        tag = "_".join(s.split("_")[:2])
                        cell = lookup.get(tag, {})
                        yield dict(
                            model=label,
                            gene=g,
                            trait=r["gwas_trait"],
                            condition=r["condition_name"],
                            cell_label=cell.get("Cell type", ""),
                            cell_class=cell.get("Category", ""),
                            ensembl=r["phenotype_id"],
                            snp=r["snp_id"],
                            nsnps=r["nsnps"],
                            h3=pp[3],
                            h4=pp[4],
                            qtl_p=r["qtl_pval"],
                            gwas_p=r["gwas_pval"],
                            qtl_lead=r["qtl_lead"],
                            gwas_lead=r["gwas_lead"],
                            candidate=int(g in genes),
                        )
                audits.append(dict(model=label, trait=fn[:-3], records=n, pp80=hit))
    write(G / "coloc_counts.tsv", audits)


write(G / "coloc.tsv.gz", coloc())
write(
    G / "eqtl_index.tsv.gz",
    (
        dict(
            gene=sy.get(r["phenotype_id"], ""),
            ensembl=r["phenotype_id"],
            variant=r["variant_id"],
            clump=r["qtl_clump_index"],
        )
        for r in rows(p / "adebe3")
    ),
)
pq = []
w = openpyxl.load_workbook((p / "255fe6").open("rb"), read_only=True, data_only=True)
for rs, c, pos, ea, oa, probe, g, i, d, pv, q in list(w.active.values)[4:]:
    if not rs:
        continue
    assert 0 <= float(pv) <= 1 and 0 <= float(q) <= 1
    pq.append(
        dict(
            source="10.1371/journal.pgen.1006565_S4",
            gene=g,
            marker=probe,
            rs=rs,
            allele=ea,
            p=pv,
            reported_fdr=q,
            direction=d,
            role="source_filtered_50pct_fdr",
        )
    )
w = openpyxl.load_workbook((p / "6dfbfa").open("rb"), read_only=True, data_only=True)
for g, rs, c, pos, ea, cd, dc, uc, du, pv in list(w.worksheets[12].values)[4:5478]:
    if not rs:
        continue
    assert 0 <= float(pv) <= 1
    pq.append(
        dict(
            source="10.1093/ecco-jcc/jjab157_S13",
            gene="",
            marker=g,
            rs=rs,
            allele=ea,
            p=pv,
            reported_fdr="",
            direction="",
            role="IBD_first_round_protein_label",
        )
    )
write(G / "pqtl.tsv.gz", pq)
print("pqtl", len(pq))
