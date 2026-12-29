"""One output row for each official probe, using only unambiguous active human GeneIDs."""

from pathlib import Path
import csv, gzip, os, hashlib, collections, re, sqlite3, io
from fetch_platforms import url

root = Path(__file__).resolve().parent
reg = Path(
    os.environ.get("HIMO_REGISTRY", root.parents[1] / "source_registry" / "source_registry.sqlite")
).resolve()
db = sqlite3.connect(reg.as_uri() + "?mode=ro&immutable=1", uri=True)


def write(name, fields, rows):
    path = root / name
    with path.open("wb") as raw:
        out = (
            gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0, compresslevel=4)
            if name.endswith(".gz")
            else raw
        )
        with io.TextIOWrapper(out, encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(fields.split())
            w.writerows(rows)


def digest(p):
    with open(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


reference, src = db.execute(
    "select path,url from manifest where name='Human.GRCh38.p13.annot.tsv.gz'"
).fetchone()
sources = [("GRCh38.p13", "gene", "NCBI gene reference", "", src, digest(reference))]
with gzip.open(reference, "rt") as f:
    ref = {
        r["GeneID"]: r["Symbol"]
        for r in csv.DictReader(f, delimiter="\t")
        if r["Status"] == "active" and r["Symbol"]
    }
number = collections.Counter(ref.values())


def read_gpl(g, fmt):
    p = root / "sources" / f"{g}.{fmt}.gz"
    result = {}
    meta = {}
    with gzip.open(p, "rt", errors="replace") as f:
        for l in f:
            if " = " in l:
                a, b = l.split(" = ", 1)
                meta[a] = b.strip()
            if l.startswith("!platform_table_begin"):
                break
        assert meta.get("^PLATFORM", meta.get("!Annotation_platform")) == g
        title = meta.get("!Platform_title", meta.get("!Annotation_platform_title"))
        date = meta.get("!Platform_last_update_date", meta.get("!Annotation_date"))
        sources.append((g, fmt, title, date, url(g, fmt), digest(p)))
        cols = next(f).strip().split("\t")
        mark = cols.index("Gene Symbol" if fmt == "soft" else "Gene symbol")
        gene = cols.index("ENTREZ_GENE_ID" if fmt == "soft" else "Gene ID")
        for l in f:
            if l.startswith("!platform_table_end"):
                break
            v = l.rstrip("\r\n").split("\t")
            assert len(v) > max(mark, gene) and v[0] not in result
            result[v[0]] = (v[mark].strip(), v[gene].strip())
        else:
            raise ValueError("incomplete platform table")
    return result


def classify(probe, s, ids, a, id2):
    if probe.upper().startswith("AFFX"):
        return "control", ""
    if any("///" in z for z in (s, a, ids, id2)):
        return "ambiguous", ""
    if probe.endswith("_x_at"):
        return "cross_hybridization_flag", ""
    vals = set(x for x in (ids, id2) if x and x != "---")
    if len(vals) > 1:
        return "conflicting_ids", ""
    if not vals:
        return "no_gene_id", ""
    gene = next(iter(vals))
    if gene not in ref:
        return "unverified_gene_id", ""
    symbol = ref[gene]
    if number[symbol] != 1:
        return "ambiguous_symbol", ""
    if not re.fullmatch(r"[a-zA-Z0-9_.-]+", symbol):
        return "inspect_symbol", ""
    if not (a or s):
        return "missing_source_symbol", ""
    return "unique", symbol


summary = []
out = []
audit = []
project_log = []
for g, gs in [("GPL13158", ["GSE92415", "GSE79149"]), ("GPL570", ["GSE16134", "GSE10334"])]:
    soft = read_gpl(g, "soft")
    annot = read_gpl(g, "annot")
    assert set(soft) == set(annot), (g, len(soft), len(annot))
    stats = collections.Counter()
    syms = set()
    for probe, (s, i) in soft.items():
        a, j = annot[probe]
        status, symbol = classify(probe, s, i, a, j)
        out.append([g, probe, symbol, status])
        audit.append([g, probe, s, i, a, j, (i or j) if symbol else "", symbol, status])
        if symbol:
            syms.add(symbol)
        stats[status] += 1
    print(g, len(soft), stats, len(syms), flush=True)
    for reason, n in stats.items():
        summary.append([g, reason, n, len(syms) if reason == "unique" else ""])
    for gsname in gs:
        project = "GEO/" + gsname
        [(path, k)] = db.execute(
            "select distinct review_path,file_id from v_project_files where project=? and name like '%series_matrix%'",
            (project,),
        ).fetchall()
        tags = set()
        platforms = set()
        with gzip.open(path, "rt", errors="replace") as fp:
            for l in fp:
                fields = l.strip().split("\t")
                if l.startswith("!Sample_data_processing"):
                    tags.update(v.strip('"') for v in fields[1:])
                if l.startswith("!Sample_platform_id"):
                    platforms.update(v.strip('"') for v in fields[1:])
                if l.startswith("!series_matrix_table_begin"):
                    cols = next(fp).strip().split("\t")[1:]
                    break
            probes = [
                l.partition("\t")[0].strip('"') for l in fp if l.strip() and not l.startswith("!")
            ]
        assert len(probes) == len(soft) and set(probes) == set(soft)
        assert platforms == {g} and len(tags) == 1
        project_log.append(
            [project, g, k, len(cols), len(probes), stats["unique"], len(syms), next(iter(tags))]
        )
write("array_map.tsv.gz", "platform probe_id symbol status", out)
write(
    "mapping_evidence.tsv.gz",
    "platform probe_id soft_symbol soft_entrez annot_symbol annot_entrez gene_id symbol status",
    audit,
)
write("mapping_summary.tsv", "platform status probes genes", summary)
write("mapping_sources.tsv", "platform source title date url cached_sha256", sources)
write(
    "matrix_check.tsv",
    "project platform file_id n_columns n_probes n_unique_probes n_genes source_processing",
    project_log,
)
