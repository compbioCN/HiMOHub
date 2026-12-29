"""reference atlas metadata screening. Read only public original metadata and named cells."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, gzip, io, json, re, sys, hashlib
import numpy as np

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
from ileum362.prepare import rows, table, load, summary, ROOT, S8, S9, S27, S46

P1 = ROOT / "source_registry/tables"
UNITS = defaultdict(list)
for u in rows(S27 / "perstudy/units.tsv"):
    UNITS[int(u["id"])].append(u)
PROJECTS = {i: us[0]["project"] for i, us in UNITS.items()}
IDS = {v: k for k, v in PROJECTS.items()}
STUDY = {IDS[r["project"]]: r for r in rows(P1 / "studies.tsv") if r["project"] in IDS}
MANIFEST = defaultdict(list)
FILES = {}
GEO = defaultdict(list)
with (P1 / "manifest.tsv").open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        for p in r["projects"].split("|"):
            if p not in IDS:
                continue
            MANIFEST[IDS[p]].append(r)
            FILES[r["file_id"]] = r
            if r["name"].endswith("series_matrix.txt.gz"):
                GEO[IDS[p]].append(r)
REG = load(S46 / "index/registry.json")
RAW = {
    k: np.load(S9 / "population" / (k + ".npy"), mmap_mode="r")
    for k in (
        "archive_row",
        "source_index",
        "donor",
        "project",
        "unit",
        "tissue",
        "cluster",
        "total",
        "scale",
    )
}
NAMES = load(S9 / "population/categories.json")
SELECTED = np.load(S8 / "release/analysis_rows.npy", mmap_mode="r")


def project_key(i):
    return UNITS[i][0]["block"]


def audit_population():
    assert len(PROJECTS) == len(REG) == len(STUDY) == 260 and len(GEO) == 195
    assert len(SELECTED) == 23031807 and np.array_equal(RAW["archive_row"], SELECTED)
    db = summary()
    try:
        assert db.execute(
            "select count(*),sum(n),sum(cell),sum(nucleus),sum(clusters) from analysis_lineages"
        ).fetchone() == (33, 23031807, 18770949, 4260858, 258)
        actual = {
            p: (n, d)
            for p, n, d in db.execute("select project,profiles,donor_codes from analysis_projects")
        }
        linked = {
            (p, u): (b, n)
            for p, u, b, n in db.execute(
                "select project,unit,block,sum(n)from analysis_strata group by project,unit,block"
            )
        }
    finally:
        db.close()
    assert len(actual) == 260 and len(set(k[0] for k in linked.values())) == 240
    for i, project in PROJECTS.items():
        assert sum(int(u["keep"]) for u in UNITS[i]) == actual[project][0]
        for u in UNITS[i]:
            a, b = int(u["a"]), int(u["b"])
            assert project == u["project"]
            assert (
                (project_key(i), b - a)
                == linked[(project, u["unit"])]
                == (u["block"], int(u["keep"]))
            )
            assert {NAMES["unit"][x] for x in np.unique(RAW["unit"][a:b])} == {u["unit"]}
    return actual


def series(i):
    study = {}
    samples = {}
    for row in GEO[i]:
        with gzip.open(row["path"], "rt", errors="replace") as f:
            info = {}
            char = []
            for r in csv.reader(f, delimiter="\t"):
                if not r:
                    continue
                key = r[0]
                if key == "!series_matrix_table_begin":
                    break
                values = r[1:]
                if key == "!Sample_characteristics_ch1":
                    char.append(values)
                if key in (
                    "!Series_overall_design",
                    "!Series_summary",
                    "!Series_title",
                    "!Series_pubmed_id",
                    "!Series_relation",
                ):
                    study.setdefault(key[8:], set()).update(values)
                if key in (
                    "!Sample_geo_accession",
                    "!Sample_title",
                    "!Sample_source_name_ch1",
                    "!Sample_platform_id",
                    "!Sample_organism_ch1",
                    "!Sample_description",
                ):
                    info[key[8:]] = values
            for j, gsm in enumerate(info.get("geo_accession", ())):
                item = {k: v[j] for k, v in info.items() if len(v) > j}
                for v in char:
                    if j >= len(v):
                        continue
                    k, sep, x = v[j].partition(": ")
                    if sep:
                        item[k.strip().lower()] = x.strip()
                if gsm in samples and item != samples[gsm]:
                    raise ValueError((i, gsm))
                samples[gsm] = item
    return study, samples


def files(i):
    return {
        f["file_id"]: f for f in MANIFEST[i] if f["file_id"] in {x["file_id"] for x in UNITS[i]}
    }


def orig_rows(i):
    out = []
    for u in UNITS[i]:
        a, b = int(u["a"]), int(u["b"])
        src = RAW["source_index"][a:b]
        obs = (S8 / u["matrix"]).parent / "obs.tsv.gz"
        with gzip.open(obs, "rb") as f:
            assert next(f).startswith(b"row\t")
            ix = np.fromiter((int(s.split(b"\t", 1)[0]) for s in f), dtype="i8")
        assert (
            len(ix) == load(obs.parent / "meta.json")["n"]
            and src.min() >= 0
            and src.max() < len(ix)
        )
        out.append(ix[src])
    out = np.concatenate(out)
    assert len(out) == len(np.unique(out))
    return out


def selected_ids(i, key):
    return np.concatenate([RAW[key][int(u["a"]) : int(u["b"])] for u in UNITS[i]])


def h5ad(i, extra):
    import h5py

    (f,) = files(i).values()
    ix = orig_rows(i)
    with h5py.File(f["path"], "r") as h:
        obs = h["obs"]

        def field(k):
            d = obs[k]
            if isinstance(d, h5py.Group):
                code = d["codes"][:][ix]
                labels = np.array([*d["categories"].asstr()[:], ""], dtype=object)
                return labels[code]
            if d.dtype.kind == "O":
                return d.asstr()[:][ix]
            return d[:][ix]

        data = {k: field(k) for k in ("tissue", "donor_id", "disease", "is_primary_data", *extra)}
        assert data["is_primary_data"].all()
        donors = selected_ids(i, "donor")
        links = set(zip(donors, data["donor_id"]))
        assert len(links) == len({row[0] for row in links}) == len({row[1] for row in links})
        assert not any(s in ("", "unknown") for _, s in links)
        keys = [k for k in h["uns"] if re.search("cit|title|doi|author|desc", k, re.I)]
        text = {
            key: str(h["uns"][key].asstr()[()])[:900]
            for key in keys
            if isinstance(h["uns"][key], h5py.Dataset) and h["uns"][key].dtype.kind == "O"
        }
    return data, text
