from common import *
from itertools import chain

ref = read(p2 / "design/gene_reference.tsv")
symbols = Counter(x["Symbol"] for x in ref)
gids = Counter(x["GeneID"] for x in ref)
gene = {
    x["GeneID"]: x["Symbol"]
    for x in ref
    if gids[x["GeneID"]] == 1 and x["GeneID"] and symbols[x["Symbol"]] == 1
}
log = []
ens = Counter(x["EnsemblGeneID"] for x in ref)
ensmap = {
    x["EnsemblGeneID"]: x["Symbol"]
    for x in ref
    if x["EnsemblGeneID"] and ens[x["EnsemblGeneID"]] == 1 and symbols[x["Symbol"]] == 1
}


def alternate(afile):
    alt = {}
    with gzip.open(Path("sources") / afile, "rt", errors="replace") as fh:
        header = next(fh).strip().split("\t")
        for line in fh:
            fields = line.split("\t")
            if len(fields) > 7:
                alt[fields[0]] = (fields[3:6], fields[7])
    return alt


def uniq(v):
    used = set(v.strip().split(" /// "))
    return next(iter(used)) if len(used) == 1 else ""


with (work / "array_map.tsv").open("w") as out:
    out.write("platform\tfeature\tsymbol\n")
    for p in sorted(
        list((p3 / "bulk/sources").glob("*.annot.gz")) + list(Path("sources").glob("GPL*.gz"))
    ):
        g = p.name.split(".")[0]
        n = ok = 0
        seen = set()
        gen = set()
        with gzip.open(p, "rt", errors="replace") as f:
            if p.name.endswith("annot.gz"):
                for l in f:
                    if l.startswith("!platform_table_begin"):
                        break
            head = next(f).rstrip("\r\n").split("\t")
            if not head[0] == "ID":
                raise ValueError(g, head[:2])
            if g in ["GPL16686", "GPL23159"]:
                other = alternate(
                    "GPL17692.features.gz" if g == "GPL16686" else "GPL23126.features.gz"
                )
            attr = next(
                (
                    key
                    for key in (
                        "Gene ID",
                        "gene_assignment",
                        "EntrezID",
                        "EntrezGeneID",
                        "Gene Symbol",
                        "Entrez Gene",
                        "Entrez Gene ID",
                        "LOCUSLINK_ID",
                        "Entrez_Gene_ID",
                        "ENTREZ_GENE_ID",
                        "GeneID",
                        "GENE_SYMBOL",
                        "GeneName",
                        "ORF",
                    )
                    if key in head
                ),
                "",
            )
            if g in ["GPL16686", "GPL23159"]:
                attr = "same_id_strand_start_stop"
            if g in ["GPL22067", "GPL16209", "GPL17585", "GPL5188"]:
                attr = ""
            for line in f:
                if line.startswith("!platform_table_end"):
                    break
                v = line.rstrip("\n\r").split("\t")
                if not v or len(v) != len(head):
                    continue
                key = v[0]
                n += 1
                if not attr or not key or key in seen:
                    continue
                seen.add(key)
                if key.upper().startswith("AFFX") or key.endswith("_x_at"):
                    continue
                if "CONTROL_TYPE" in head and v[head.index("CONTROL_TYPE")] not in (
                    "",
                    "0",
                    "FALSE",
                    "false",
                    "ignore",
                ):
                    continue
                if attr == "same_id_strand_start_stop":
                    if key not in other:
                        continue
                    coords, val = other[key]
                    if coords != (v[1:4] if g == "GPL16686" else v[3:6]):
                        continue
                else:
                    val = v[head.index(attr)].strip()
                if attr in ("gene_assignment", "same_id_strand_start_stop"):
                    entries = {
                        z.split(" // ")[-1].strip()
                        for z in val.split(" /// ")
                        if z.split(" // ")[-1].strip().isdigit()
                    }
                    if len(entries) != 1:
                        continue
                    sym = gene.get(next(iter(entries)), "")
                elif attr == "ORF":
                    if g == "GPL24532":
                        sym = gene.get(val, "")
                    elif g == "GPL19833":
                        sym = ensmap.get(val, "")
                    elif g == "GPL23961":
                        sym = val if symbols[val] == 1 else ""
                    else:
                        continue
                elif attr in ("GENE_SYMBOL", "GeneName", "Gene Symbol"):
                    sym = val if symbols[val] == 1 else ""
                else:
                    sym = gene.get(uniq(val), "")
                if attr == "Gene ID" and (not v[2] or "///" in v[2]):
                    continue
                if not re.fullmatch(r"[a-zA-Z0-9_.-]+", sym):
                    continue
                ok += 1
                gen.add(sym)
                out.write(f"{g}\t{key}\t{sym}\n")
        log.append(
            dict(
                platform=g,
                source=p.name,
                annot_sha256=digest(p),
                n_rows=n,
                n_mapped=ok,
                n_genes=len(gen),
                field=attr,
            )
        )
        print(g, attr, n, ok, len(gen), flush=True)
    with gzip.open(p2 / "annotation/array_map.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] == "unique":
                out.write(f"{r['platform']}\t{r['probe_id']}\t{r['symbol']}\n")
write("platforms.tsv", log)
