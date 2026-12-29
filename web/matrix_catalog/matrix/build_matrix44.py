"""Build project-local clinical group keys. Never join on study counts or inferred ordering."""

import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from extract44 import extract

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MX = ROOT / "backend/multi31"
BK = MX.parent / "bulk31"
MET = ROOT / "assay_comparisons/metabolite"
EXT = ROOT / "assay_comparisons/extended/tables"
UNITS = {"GSM columns", "samples", "assay columns", "libraries", "runs", "sample columns"}


def tsv(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def encode(data):
    keys = {}
    return [keys.setdefault(x, len(keys) + 1) if x else None for x in data]


def group_options(columns):
    """Keep repeated public categories, with source spellings and one-based column numbers."""
    groups = {}
    for field, labels in columns.items():
        arms = defaultdict(list)
        for j, label in enumerate(labels, 1):
            value = " ".join((label or "").split())
            if (
                not value
                or len(value) > 130
                or re.search(
                    r"(^|:|\s)(?:unknown|unassigned|na|n/a|null|unspecified|not available|pooled qc|quality control|qc|blank)$",
                    value,
                    re.I,
                )
            ):
                continue
            arms[value].append(j)
        arms = {k: v for k, v in arms.items() if len(v) >= 3}
        if 2 <= len(arms) <= 60 and arms not in groups.values():
            groups[field] = arms
    return groups


def pride(files, folder):
    """Match exp_key to each PRIDE file and independently recover each matrix column numerically."""
    key = next(x for x in files if x["name"] == "exp_key.csv")
    with open(key["path"], encoding="utf-8-sig", newline="") as f:
        records = list(csv.DictReader(f))
    labels = {r["mzIdentML"].removesuffix(".mzid"): r["Condition"] for r in records}
    paths = {
        r["name"].removesuffix(".pride.mztab.gz"): r["path"]
        for r in files
        if r["name"].endswith(".pride.mztab.gz")
    }
    assert len(records) == len(labels) == len(paths) == 12 and set(paths) == set(labels)
    matrix = np.load(folder / "matrix.npy", mmap_mode="r")
    accessions = (folder / "names.txt").read_text().splitlines()
    symbols = defaultdict(set)
    arms = [None] * matrix.shape[1]
    audit = []
    for stem, path in paths.items():
        counts = defaultdict(float)
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith("PRH\t"):
                    assert line.split("\t")[10] == "num_psms_ms_run[1]"
                if not line.startswith("PRT\t"):
                    continue
                col = line.split("\t")
                if col[10] != "null":
                    counts[col[1]] += float(col[10])
                gene = re.search(r"\bGN=(\S+)", col[2])
                if gene and "OS=Homo sapiens" in col[2]:
                    symbols[col[1]].add(gene[1])
        assert not set(counts).difference(accessions)
        u = np.array([counts.get(k, np.nan) for k in accessions])
        (j,) = [j for j in range(len(arms)) if np.array_equal(matrix[:, j], u, equal_nan=True)]
        assert arms[j] is None
        arms[j] = labels[stem]
        audit.append(
            (j + 1, f"S{j + 1:04d}", stem + ".mzid", labels[stem], int(np.isfinite(u).sum()))
        )
    assert Counter(arms) == {"Control": 6, "with Nasal Polyps": 6}
    with (HERE / "pride_columns.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "label", "mzIdentML", "Condition", "measured"])
        w.writerows(sorted(audit))
    genes = {k: next(iter(g)) for k, g in symbols.items() if len(g) == 1}
    (HERE / "pride_genes.json").write_text(json.dumps(genes, sort_keys=True))
    print(
        "PXD004144",
        len(genes),
        "human accessions with one deposited GN symbol, verified",
        matrix.shape,
    )
    return {"Disease": arms}


def main():
    geo = defaultdict(dict)
    for r in tsv(ROOT / "source_registry/tables/geo_samples.tsv.gz"):
        if r["organism"] != "Homo sapiens":
            continue
        data = dict(
            donor=r["donor_id"],
            diagnosis=r["disease_raw"],
            category=r["disease_field"],
            group=r["group_label"],
            tissue=r["tissue"],
            treatment=r["treatment"],
            response=r["response"],
            visit=r["time_state"],
            sex=r["sex"],
            cell=r["cell_type_raw"],
        )
        ids = geo[r["project"]]
        for id_ in [r["sample_id"], r["title"]]:
            if id_:
                if id_ not in ids:
                    ids[id_] = data
                elif ids[id_] != data:
                    ids[id_] = {}

    def match(project, labels):
        records = [geo[project].get(x, {}) for x in labels]
        cols = {}
        cat = {x.get("category") for x in records if x.get("diagnosis")}
        if len(cat) == 1:
            (key,) = cat
            title = "Disease" if re.search("diagnosis|disease", key, re.I) else key.capitalize()
            cols[title] = [x.get("diagnosis") for x in records]
        for field in ("group", "tissue", "treatment", "response", "visit", "sex", "cell"):
            cols[{"group": "Sample group", "cell": "Cell type"}.get(field, field.title())] = [
                x.get(field) for x in records
            ]
        return cols, [x.get("donor") for x in records]

    sources = defaultdict(list)
    for f in tsv(MX / "src.tsv"):
        sources[int(f["idx"])].append(f)
    metabolites = defaultdict(list)
    for r in tsv(MET / "samples.tsv.gz"):
        metabolites[r["file_id"][:9]].append(r)
    db = {}

    def save(kind, x, fields, donors, source):
        n = x["n"]
        assert len(donors) == n and all(len(v) == n for v in fields.values())
        groups = group_options(fields)
        db[x["key"]] = dict(
            kind=kind,
            idx=x["idx"],
            n=n,
            fields=groups,
            donors=encode(donors) if any(donors) else [],
            source=source if groups else "",
        )

    for items in json.loads((MX / "matrices.json").read_text()).values():
        for x in items:
            if x["unit"] not in UNITS or x["n"] < 6 or x["assay"] == "sc/snRNA":
                continue
            k = x["key"]
            folder = MX / "mat" / k
            info = json.loads((folder / "info.json").read_text())
            fields, donors, source = {}, [None] * x["n"], ""
            if k == "1799_main":
                fields = pride(sources[1799], folder)
                source = "PXD004144 · exp_key.csv (Condition), matched to all 12 PRIDE mzTab profiles. PSM counts measure spectrum matches. Missing values are excluded."
            elif x["unit"] == "GSM columns":
                fields, donors = match(x["project"], info["labels"])
                source = "GEO sample annotations linked by project and GSM accession."
            elif k in ("1794_micro", "3145_asv"):
                records = list(tsv(EXT / (x["origin"] + "_samples.tsv")))
                npz = np.load(EXT / (x["origin"] + ".npz"))
                counts = npz["raw" if k == "1794_micro" else "counts"]
                assert np.array_equal(counts.sum(axis=1), [int(v["depth"]) for v in records])
                assert np.array_equal(
                    npz["genus" if k == "1794_micro" else "counts"].T,
                    np.load(folder / "matrix.npy"),
                )
                fields = (
                    {"Study arm": [r["arm"] for r in records]}
                    if k == "1794_micro"
                    else {"Visit": [r["time"] for r in records]}
                )
                donors = [r["donor"] for r in records]
                source = "Study sample ledger linked to the count matrix and validated against sequencing depth."
            elif k.split("_")[-1].startswith("m") and (
                rows := metabolites.get(k.split("_")[-1][1:])
            ):
                rows.sort(key=lambda x: int(x["column"]))
                assert all(r["project"] == x["project"] for r in rows)
                npz = np.load(MET / "input" / (rows[0]["file_id"][:16] + ".npz"))
                assert list(npz["sample_keys"]) == [r["sample_key"] for r in rows]
                assert np.array_equal(npz["values"], np.load(folder / "matrix.npy"), equal_nan=True)
                fields = {"Study group": [r["source_group"] for r in rows]}
                donors = [r["source_subject_code_hash"] or r["specimen_key"] for r in rows]
                source = "Deposited sample groups matched by file, sample key and assay column."
                if x["project"] == "Workbench/ST000218":
                    # figure sources design.py documents reused source subject identifiers.
                    donors = [None] * x["n"]
                    source += " Subject identifiers were reused. Only sample-level comparisons are available."
            else:
                fields, donors, source = extract(sources, folder, info, match)
            save("mx", x, fields, donors, source)
    for item in json.loads((BK / "index.json").read_text()).values():
        for x in item["matrices"]:
            if x["n"] < 6 or "QC only" in x["units"]:
                continue
            k = x["key"]
            m = json.loads((BK / "data" / (k + ".json")).read_text())
            fields = {}
            donors = [r.get("donor") for r in m["samples"]]
            if (BK / "sources" / (k + ".json")).exists():
                labels = json.loads((BK / "sources" / (k + ".json")).read_text())["samples"]
                if len(set(labels)) == len(labels):
                    fields, _ = match(item["project"], labels)
            for col in m["fields"]:
                title = {"group": "Sample group"}.get(col, col.title())
                if col in m["comparisons"]:
                    title = "Study contrast " + col
                fields[title] = [r.get(col) for r in m["samples"]]
            save(
                "bk",
                m,
                fields,
                donors,
                "Study matrix annotations and linked GEO or analysis groups.",
            )
    visible = set(json.loads((HERE.parent / "counts/visible_idx.json").read_text()))
    db = {k: v for k, v in db.items() if v["idx"] in visible}
    (HERE / "groups.tmp").write_text(json.dumps(db, ensure_ascii=False, separators=(",", ":")))
    (HERE / "groups.tmp").replace(HERE / "groups.json")
    for kind in ("mx", "bk"):
        subset = [v for v in db.values() if v["kind"] == kind]
        print(
            kind,
            len(subset),
            "matrices;",
            sum(bool(v["fields"]) for v in subset),
            "with categories;",
            len(set(v["idx"] for v in subset if v["fields"])),
            "studies",
        )


if __name__ == "__main__":
    main()
