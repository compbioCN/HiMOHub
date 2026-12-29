from common import *
import re

ref = read(p2 / "design/gene_reference.tsv")


def unique(k):
    n = collections.Counter(x[k] for x in ref)
    return {x[k]: x["Symbol"] for x in ref if n[x[k]] == 1 and x[k] and symbols[x["Symbol"]] == 1}


symbols = collections.Counter(x["Symbol"] for x in ref)
gene = unique("GeneID")
rows = []
log = []
for p in sorted(Path(p3 / "bulk/sources").glob("*.annot.gz")):
    g = p.name.split(".")[0]
    n = ok = 0
    with gzip.open(p, "rt", errors="replace") as f:
        for l in f:
            if l.startswith("!platform_table_begin"):
                break
        assert next(f).startswith("ID\tGene title\tGene symbol\tGene ID\t")
        seen = set()
        for l in f:
            if l.startswith("!platform_table_end"):
                break
            v = l.rstrip("\r\n").split("\t")
            key, name, gs = v[0], v[2].strip(), v[3].strip()
            assert key not in seen
            seen.add(key)
            n += 1
            sym = gene.get(gs, "")
            if (
                key.upper().startswith("AFFX")
                or key.endswith("_x_at")
                or not name
                or "///" in name
                or not re.fullmatch(r"[a-zA-Z0-9_.-]+", sym)
            ):
                sym = ""
            if sym:
                ok += 1
                rows.append(dict(platform=g, feature=key, symbol=sym))
    log.append(dict(platform=g, annot_sha256=digest(p), n_probes=n, unique_probes=ok))
    print(g, n, ok)
with gzip.open(p2 / "annotation/array_map.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["status"] == "unique":
            rows.append(dict(platform=r["platform"], feature=r["probe_id"], symbol=r["symbol"]))
write(Path(os.getenv("HIMO_WORK", "work")) / "array_map.tsv", rows)
write("platforms.tsv", log)
