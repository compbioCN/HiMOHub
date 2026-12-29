from hlib import *
import bisect

# Keep one annotation per CpG only for unambiguous +/- 1000 bp TSS links on autosomes.
tx = collections.defaultdict(list)
with gzip.open("hg19.refGene.txt.gz", "rt") as f:
    for row in csv.reader(f, delimiter="\t"):
        chrom = row[2].removeprefix("chr")
        strand = row[3]
        if not chrom.isdigit() or not row[1].startswith(("NM_", "NR_")):
            continue
        tss = int(row[4]) + 1 if strand == "+" else int(row[5])
        tx[chrom].append((tss, row[12], strand, row[1]))
for k in tx:
    tx[k].sort()
coords = {k: [x[0] for x in v] for k, v in tx.items()}
annotation = {}
qc = collections.Counter()
with gzip.open("GPL21145.soft.gz", "rt", errors="replace") as f:
    for l in f:
        if l.startswith("!platform_table_begin"):
            break
    header = next(f).strip().split("\t")
    for l in f:
        if l.startswith("!platform_table_end"):
            break
        z = l.strip("\n").split("\t")
        cg = z[0]
        chrom = z[11]
        qc["probes"] += 1
        if z[10] != "37" or chrom not in tx or not z[12].isdigit() or not cg.startswith("cg"):
            continue
        qc["autosomal_cg"] += 1
        pos = int(z[12])
        co = coords[chrom]
        matches = tx[chrom][
            bisect.bisect_left(co, pos - 1000) : bisect.bisect_right(co, pos + 1000)
        ]
        if len(set(a[1] for a in matches)) != 1:
            continue
        tss, gene, strand, acc = min(matches, key=lambda a: (abs(a[0] - pos), a[3]))
        assert cg not in annotation
        annotation[cg] = (
            gene,
            chrom,
            pos,
            strand,
            tss,
            acc,
            (pos - tss) * (1 if strand == "+" else -1),
        )
qc["single_gene_near_TSS"] = len(annotation)
links = read(p1 / "tables/oral_assay_links.tsv")
assert len(links) == 36 and all(r["status"] == "metadata_match" for r in links)
pr = {r["sample_id"]: r for r in read(p2 / "design/samples.tsv") if r["job"] == "PD_RNA"}
assert all(
    pr[r["rna_gsm"]]["column"] == r["specimen_code"] and pr[r["rna_gsm"]]["batch"] == r["batch"]
    for r in links
)
write(
    "work/methyl_samples.tsv",
    "sample methyl arm age sex batch",
    [
        (
            r["rna_gsm"],
            r["methyl_gsm"],
            *[pr[r["rna_gsm"]][k] for k in ["arm", "age", "sex", "batch"]],
        )
        for r in links
    ],
)
print(qc, flush=True)
used = []
with (
    gzip.open(asset("GSE173081_series_matrix.txt.gz"), "rt") as f,
    open("work/methyl.tsv", "w") as out,
):
    for l in f:
        if l.startswith("!series_matrix_table_begin"):
            break
    h = next(f).replace('"', "").strip().split("\t")[1:]
    assert set(h) == set(r["methyl_gsm"] for r in links)
    out.write("probe\t" + "\t".join(h) + "\n")
    for l in f:
        if l.startswith("!series_matrix_table_end"):
            break
        cg, value = l.split("\t", 1)
        cg = cg.strip('"')
        qc["matrix_n"] += 1
        if cg in annotation:
            out.write(cg + "\t" + value)
            used.append((cg, *annotation[cg]))
qc["selected"] = len(used)
qc["genes"] = len(set(t[1] for t in used))
print(qc)
write(
    "methyl_annotation.tsv.gz", "probe gene chr hg19_pos strand hg19_tss accession distance", used
)
write("methyl_qc.tsv", "metric count", qc.items())
