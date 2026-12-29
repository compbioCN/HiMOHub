from common import *
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import tempfile, io

work = Path("work")
work.mkdir(exist_ok=True)
arrays = [
    55235,
    55457,
    55584,
    166388,
    209567,
    21942,
    26484,
    28750,
    36807,
    56649,
    61635,
    84844,
    19187,
    23832,
    38616,
    48280,
    113469,
    125818,
    137340,
    143303,
    169568,
    212331,
    47598,
    53431,
    73754,
    11501,
    114669,
    48634,
    93272,
    147878,
    147880,
]
rna = [
    89408,
    130955,
    185263,
    154926,
    153739,
    153740,
    117875,
    173735,
    173789,
    181364,
    186054,
    195599,
    199819,
    200977,
    226933,
    237920,
    241238,
    98422,
    303468,
    117405,
    123496,
    97165,
]
fn = {89408: "GSE89408_GEO_count_matrix_rename.txt.gz", 97165: "GSE97165_GEO_count_matrix.txt.gz"}
for g in arrays:
    fn[g] = f"GSE{g}_series_matrix.txt.gz"
for g in rna:
    if g not in fn:
        fn[g] = cols("select best_name from contrast_queue where project=?", "GEO/GSE" + str(g))[0]
paths = {g: next(x for x in files(g) if x["name"] == fn[g]) for g in fn}


def probe(g):
    f = paths[g]
    assert f["disposition"] == "screened", (f["name"], f["disposition"])
    p = Path(f["review_path"])
    p = p if p.is_absolute() else p1 / p
    assert p.stat().st_size == int(f["actual_bytes"])
    cache = work / f"{g}.gz"
    if not cache.exists() or digest(cache) != digest(p):
        tmp = work / f"{g}.tmp"
        with p.open("rb") as src, tmp.open("wb") as o:
            import shutil

            shutil.copyfileobj(src, o, 4 * 1024 * 1024)
        tmp.replace(cache)
    sha = digest(cache)
    processing = []
    pmids = []
    with gzip.open(cache, "rt", errors="strict") as src:
        if g in arrays:
            for l in src:
                if l.startswith("!Sample_data_processing"):
                    processing.append(l.strip().split("\t")[1].strip('"'))
                if l.startswith("!Series_pubmed_id"):
                    pmids.append(l.strip().split("\t")[1].strip('"'))
                if l.startswith("!series_matrix_table_begin"):
                    break
        delim = "," if ".csv." in fn[g] else "\t"
        reader = csv.reader(src, delimiter=delim)
        header = next(reader)
        sel = list(islice(reader, 250))
        first = sel[0]
        if len(header) == len(first) - 1:
            header.insert(0, "feature_id")
        if len(header) != len(first):
            raise ValueError(g)
        with open(work / f"{g}.cols", "w") as o:
            o.write("\n".join(header) + "\n")
        try:
            arr = np.array([r[1:] for r in sel], float)
            stats = ",".join(str(round(x, 3)) for x in np.quantile(arr, [0, 0.25, 0.5, 0.75, 1]))
        except ValueError:
            stats = "mixed"
        print(g, len(header), header[0:3], first[:3], stats, flush=True)
        return dict(
            project=f"GEO/GSE{g}",
            filename=fn[g],
            file_id=f["file_id"],
            sha256=sha,
            n_col=len(header) - 1,
            platform_processing=" | ".join(processing).replace("\n", " "),
            pmid="|".join(pmids),
        )


with ThreadPoolExecutor(5) as ex:
    write("staged.tsv", list(ex.map(probe, arrays + rna)))
