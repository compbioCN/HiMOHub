from base import *

target = set(candidates())
catalog = []
n = 0
with gzip.open(Path(os.environ["SC_CACHE"]) / "gpl450.soft.gz", "rt", errors="replace") as f:
    for l in f:
        if l.startswith("!platform_table_begin"):
            break
    header = next(f).strip().split("\t")
    for line in f:
        if line.startswith("!platform_table_end"):
            break
        if not line.startswith("cg"):
            continue
        n += 1
        x = dict(zip(header, line.strip("\n").split("\t")))
        genes = set(x["UCSC_RefGene_Name"].split(";"))
        if len(genes) != 1 or not genes & target:
            continue
        loc = set(x["UCSC_RefGene_Group"].split(";"))
        kind = "TSS" if loc & {"TSS1500", "TSS200"} else "other"
        catalog.append(
            dict(
                probe=x["ID"],
                gene=genes.pop(),
                region=kind,
                locations="|".join(sorted(loc)),
                chr37=x["CHR"],
                pos37=x["MAPINFO"],
                snp10=int(bool(x["Probe_SNPs_10"])),
            )
        )
    else:
        raise ValueError("missing end")
print(n, len(catalog), len(set(x["gene"] for x in catalog)))
assert n > 480000 and len(catalog) > 500
write("methyl/cpg_map.tsv", catalog)
