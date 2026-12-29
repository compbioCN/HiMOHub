"""Build a local query database from available cohort inventory tables. Run again after upstream jobs finish."""

from pathlib import Path
import csv, gzip, re, hashlib, os, sqlite3, tempfile, sys, itertools

root = Path(__file__).resolve().parents[1]
os.chdir(root)
os.umask(0o077)
csv.field_size_limit(16 * 1024**2)


def ident(v):
    return '"' + v.replace('"', '""') + '"'


def digest(f):
    h = hashlib.sha256()
    with f.open("rb") as inp:
        for b in iter(lambda: inp.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def read(f):
    with (gzip.open if f.suffix == ".gz" else open)(f, "rt", encoding="utf-8-sig", newline="") as h:
        yield from csv.reader(h, delimiter="\t")


def paths():
    for k in (
        "atlas",
        "matrix",
        "modules",
        "multi",
        "therapy",
        "states",
        "inventory",
        "cells",
        "classify",
        "expanded_cells",
        "additional_labels",
        "additional_cells",
        "omitted",
    ):
        for f in sorted(Path(k).glob("*.tsv*")):
            if not (f.name.endswith(".tsv") or f.name.endswith(".tsv.gz")):
                continue
            if k == "cells" and f.name not in ("shards.tsv", "panel.tsv"):
                continue
            if k == "matrix" and f.name in ("background.tsv", "genes.tsv", "pca.tsv.gz"):
                continue
            if k == "inventory" and f.name in ("h5_genes.tsv", "mtx_genes.tsv"):
                continue
            if f.is_symlink() or not f.is_file():
                continue
            yield f


# Existing donor and specimen codes are pseudonymised again. Do not store source names, absolute paths or unstructured labels from clinical forms.
private = set(
    "donor donor_code subject subject_key patient sample sample_id sample_name sid pair pair_id donor_id patient_id individual barcode person biosample section library_id".split()
)
text_fields = set(
    "project project_id source layer lineage model dataset contrast program gene marker symbol chrom chr species name tissue group panel top30 program_id disease site id label arm state tags class file_id file record batch term cell_type sex drug visit modality block component cluster series linked_model label_group tissue_code group_name disease_code sha256 code genes_genelist accession subject_key".split()
)
omit = {
    "inventory_jobs": {"path"},
    "inventory_geo_samples": {
        "tissue_raw",
        "disease_raw",
        "cell_type_raw",
        "treatment",
        "response",
    },
    "inventory_other_samples": {"response", "treatment"},
    "therapy_members": {"label"},
    "therapy_mp_members": {"label"},
    "therapy_plan": {"fn"},
    "inventory_files": {"url"},
    "inventory_obs_profiles": {"visit", "treatment"},
    "matrix_sources": {"path"},
}


def mask(s):
    return hashlib.sha256(("h7-local-ids-v1/" + s).encode()).hexdigest()[:24]


def ingest(db, f):
    name = f.parent.name + "_" + f.name.split(".")[0]
    before = f.stat()
    rows = iter(read(f))
    keys = next(rows, [])
    if not keys:
        return None
    keep = [i for i, k in enumerate(keys) if k not in omit.get(name, set())]
    cols = [keys[i] for i in keep]
    assert len(set(k.lower() for k in cols)) == len(cols), (name, cols)
    pii = {
        k
        for k in cols
        if k.lower() in private
        or (name in ("inventory_job_units", "inventory_other_samples") and k == "unit")
        or (
            name in ("therapy_series_pairs", "therapy_mp_series_pairs")
            and k in ("L0", "Lt", "N0", "Nt")
        )
    }
    types = [
        "TEXT"
        if k in pii
        or k.lower() in text_fields
        or k.lower().endswith(("_id", "_ids", "sha", "_block", "_code", "_hash", "_key"))
        or k in ("registered", "modeled", "descriptive", "registered_diseases")
        else "NUMERIC"
        for k in cols
    ]
    db.execute(
        "CREATE TABLE "
        + ident(name)
        + " ("
        + ",".join(ident(k) + " " + v for k, v in zip(cols, types))
        + ")"
    )
    hidden = [i for i, k in enumerate(cols) if k in pii]

    def values():
        for j, raw in enumerate(rows):
            if not raw:
                continue
            if len(raw) != len(keys):
                raise ValueError((name, j + 2, len(keys), len(raw)))
            v = [raw[i] or None for i in keep]
            for i in hidden:
                if v[i] is not None:
                    v[i] = mask(v[i])
            yield v

    q = "INSERT INTO " + ident(name) + " VALUES (" + ",".join("?" for k in cols) + ")"
    db.executemany(q, values())
    n = db.execute("SELECT COUNT(*) FROM " + ident(name)).fetchone()[0]
    for k in (
        "gene",
        "program",
        "state",
        "disease_id",
        "project",
        "file_id",
        "contrast",
        "model",
        "lineage",
        "dataset",
        "record",
    ):
        if k in cols and n >= 180:
            db.execute(
                "CREATE INDEX "
                + ident(name + "__" + k)
                + " ON "
                + ident(name)
                + "("
                + ident(k)
                + (" COLLATE NOCASE" if k == "gene" else "")
                + ")"
            )
    result = dict(
        table_name=name,
        path=str(f),
        n=n,
        sha256=digest(f),
        masked="|".join(sorted(pii)),
        omitted="|".join(sorted(set(keys) - set(cols))),
    )
    assert f.stat().st_mtime_ns == before.st_mtime_ns, (f, "changed while building")
    print(name, n, flush=True)
    return result


def main():
    target = root / "cohort_inventory.sqlite"
    assert not target.is_symlink()
    report = Path("report")
    report.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root, prefix=".db7-") as folder:
        tmp = Path(folder) / target.name
        db = sqlite3.connect(tmp)
        db.executescript(
            "PRAGMA journal_mode=OFF;PRAGMA synchronous=OFF;PRAGMA temp_store=MEMORY;PRAGMA cache_size=-160000;"
        )
        catalog = [v for f in paths() if (v := ingest(db, f))]
        db.execute(
            "CREATE TABLE catalog(table_name TEXT PRIMARY KEY,path TEXT,n INTEGER,sha256 TEXT,masked TEXT,omitted TEXT)"
        )
        db.executemany(
            "INSERT INTO catalog values(?,?,?,?,?,?)", [tuple(z.values()) for z in catalog]
        )
        active = {v["table_name"] for v in catalog}
        db.execute(
            "CREATE VIEW v_program_gene AS SELECT program,gene,position,weight,votes FROM atlas_weights"
        )
        if {"expanded_cells_file_projects", "expanded_cells_index"} <= active:
            db.execute(
                "CREATE VIEW v_shards AS SELECT l.project AS accession,l.link_count,i.* FROM expanded_cells_file_projects l JOIN expanded_cells_index i USING(file_id)"
            )
        db.execute(
            "CREATE VIEW v_program_effect AS SELECT e.*, p.stable, p.blocks FROM atlas_effects e JOIN atlas_programs p USING(program)"
        )
        assert (
            db.execute("SELECT COUNT(*) FROM v_program_effect").fetchone()
            == db.execute("SELECT COUNT(*) FROM atlas_effects").fetchone()
        )
        assert (
            db.execute(
                "SELECT count(*) FROM inventory_diseases WHERE disease_id='01.01'"
            ).fetchone()[0]
            == 1
        )
        assert db.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
        db.commit()
        db.close()
        with open(Path(folder) / "catalog.tsv", "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(catalog[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(catalog)
        os.replace(tmp, target)
        os.replace(Path(folder) / "catalog.tsv", report / "catalog.tsv")
    print("PASS", len(catalog), sum(x["n"] for x in catalog), target.stat().st_size)


if __name__ == "__main__":
    main()
