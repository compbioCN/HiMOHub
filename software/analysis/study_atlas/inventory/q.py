from pathlib import Path
import os, sqlite3, csv, collections, itertools, json

base = Path(__file__).resolve().parent
phase = Path(os.getenv("HIMOHUB_SOURCE_REGISTRY", base.parents[1] / "source_registry")).resolve()
con = sqlite3.connect((phase / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
con.row_factory = sqlite3.Row
con.executescript("""create temp view scope as select distinct project,modality,disease_id from project_modalities where modality in ('单细胞/单核 RNA-seq','单细胞表面蛋白（CITE-seq／AbSeq）');
create temp view pf as select distinct project,file_id from links where modality like '%单细胞%';
create temp view ff as select distinct file_id from pf;
create temp view pp as select distinct project from scope;""")


def query(q, *par):
    return [dict(i) for i in con.execute(q, par)]


def show(q):
    for x in con.execute(q):
        print(*(k if k is not None else "-" for k in x))


def write(fn, rows, fields=None):
    rows = list(rows)
    with (base / fn).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def read(fn):
    with (base / fn).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def s(x):
    return "" if x is None else str(x)


def cat(vals):
    return "|".join(sorted(set(str(v) for v in vals if v)))
