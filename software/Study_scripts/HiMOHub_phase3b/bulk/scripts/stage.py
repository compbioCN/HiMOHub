from common import *
from sel import *
from concurrent.futures import ThreadPoolExecutor
import shutil, sys

work = Path(os.getenv("HIMO_WORK", "work"))
work.mkdir(exist_ok=True)
paths = {g: next(x for x in files(g) if x["name"] == fn[g]) for g in fn}


def probe(g):
    f = paths[g]
    assert f["disposition"] == "screened", (f["name"], f["disposition"])
    p = Path(f["review_path"])
    p = p if p.is_absolute() else p1 / p
    assert p.stat().st_size == int(f["actual_bytes"])
    cache = work / f"{g}.src"
    if not cache.exists() or cache.stat().st_size != p.stat().st_size:
        tmp = work / f"{g}.tmp"
        with p.open("rb") as src, tmp.open("wb") as o:
            shutil.copyfileobj(src, o, 4 * 1024 * 1024)
        assert tmp.stat().st_size == p.stat().st_size
        tmp.replace(cache)
    sha = digest(cache)
    processing = []
    pmids = []
    if g in arrays:
        with gzip.open(cache, "rt", errors="strict") as src:
            for l in src:
                if l.startswith("!Sample_data_processing"):
                    processing.append(l.strip().split("\t")[1].strip('"'))
                if l.startswith("!Series_pubmed_id"):
                    pmids.append(l.strip().split("\t")[1].strip('"'))
                if l.startswith("!series_matrix_table_begin"):
                    break
    print(g, fn[g], p.stat().st_size, flush=True)
    return dict(
        project=f"GEO/GSE{g}",
        filename=fn[g],
        file_id=f["file_id"],
        sha256=sha,
        platform_processing=" | ".join(processing).replace("\n", " "),
        pmid="|".join(pmids),
    )


with ThreadPoolExecutor(5) as ex:
    write("staged.tsv", list(ex.map(probe, list(rnaseq) + arrays)))
