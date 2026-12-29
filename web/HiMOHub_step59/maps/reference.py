"""Public human reference. Only unambiguous current NCBI symbols are emitted."""

from inventory import *
import sqlite3, gzip

raw = here / "raw"


def open_gz(name):
    with gzip.open(raw / (name + ".tsv.gz"), "rt", errors="replace") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def put(d, k, v):
    if not k or not v or k == "-":
        return
    if d.setdefault(k, v) != v:
        d[k] = ""


hist = {
    r["Discontinued_GeneID"]: r["GeneID"]
    for r in open_gz("human_gene_history")
    if r["GeneID"] != "-"
}
sym = {}
ens = {}
aliases = {}
genes = {}
descs = {}
for rec in open_gz("human_gene_info"):
    name = rec["Symbol"]
    gid = rec["GeneID"]
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", name):
        continue
    put(sym, name, gid)
    put(genes, gid, name)
    for key in rec["Synonyms"].split("|"):
        put(aliases, key, gid)
    for key in re.findall(r"Ensembl:(ENSG\d+)", rec["dbXrefs"]):
        put(ens, key, gid)
    for key in (rec["description"], rec["Full_name_from_nomenclature_authority"]):
        if len(key) > 8:
            put(descs, key.lower(), gid)


def entrez(key):
    if key not in genes:
        key = hist.get(key, "")
    name = genes.get(key, "")
    return name if sym.get(name) else ""


def byname(key, alt=False):
    return entrez(sym.get(key, aliases.get(key, "") if alt else ""))


def byens(key):
    return entrez(ens.get(key.split(".")[0], ""))


def write_map(k, ids, genes):
    assert len(ids) == len(genes)
    dest = here / (k + ".tsv.gz")
    tmp = dest.with_suffix(".tmp")
    with (
        tmp.open("wb") as f,
        gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0, compresslevel=3) as out,
    ):
        out.write("".join(a + "\t" + b + "\n" for a, b in zip(ids, genes)).encode())
    if dest.exists() and dest.read_bytes() == tmp.read_bytes():
        tmp.unlink()
        return dest.name
    tmp.replace(dest)
    return dest.name


def write_index(items):
    dest = here / "index.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(items, indent=2, sort_keys=True))
    tmp.replace(dest)


if __name__ == "__main__":
    gpl = {r["ID"]: entrez(r["ORF"]) for r in open_gz("GPL17930")}
    items = {}
    for row in info():
        if row["g"] != "GPL17930":
            continue
        k = row["key"]
        ids, b = before(k)
        assert set(gpl) == set(ids)
        names = [gpl[x] for x in ids]
        items[k] = write_map(k, ids, names)
        print(k, len(names), sum(bool(x) for x in names), len(set(names) - {""}))
    print(
        {
            k: gpl[k]
            for k in [
                "7503_at",
                "729739_at",
                "123722_at",
                "28231_at",
                "231_at",
                "406927_at",
                "10560_at",
                "100033813_at",
            ]
        }
    )
    # Index publication belongs only to rescue.py, after every platform has finished.
