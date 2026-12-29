"""Recover additional study annotations only when the source columns can be audited."""

from pathlib import Path
import csv, gzip, io, itertools, re, sqlite3, zipfile
from collections import defaultdict
import numpy as np
import openpyxl


def extract(sources, folder, info, match):
    k = info["key"]
    idx = info["idx"]
    n = info["n"]
    x = np.load(folder / "matrix.npy", mmap_mode="r")
    names = (folder / "names.txt").read_text().splitlines() if len(x) < 100000 else []

    def src(pattern="", i=idx):
        (path,) = [r["path"] for r in sources[i] if pattern in r["name"]]
        return path

    def sheet(pattern="", i=idx, j=0):
        return (
            openpyxl.load_workbook(
                io.BytesIO(Path(src(pattern, i)).read_bytes()), read_only=True, data_only=True
            )
            .worksheets[j]
            .values
        )

    def check(rows):
        # Numeric spot check against a complete block of source columns on the retained feature order.
        block = np.asarray(rows, dtype="float64")
        assert (
            block.shape[1] == x.shape[1]
            and len(block) >= 3
            and np.allclose(block, x[: len(block)], equal_nan=True, rtol=1e-9, atol=1e-12)
        ), k

    def verify_pivot(records, values):
        ids = sorted(records)
        assert len(ids) == n
        check([[values.get((s, name), np.nan) for s in ids] for name in names[:12]])
        return [records[s] for s in ids]

    if k == "1776_main":
        records = {}
        values = {}
        use = set(names[:12])
        with open(src()) as f:
            for row in csv.DictReader(f):
                s = row["sample.sampleKitGuid"]
                tup = tuple(
                    row["subject." + key]
                    for key in ("diseaseGroup", "progressionGroup", "biologicalSex", "subjectID")
                )
                assert records.setdefault(s, tup) == tup
                label = row["olink.assay"] + " · " + row["olink.assay_id"]
                if label in use:
                    values[s, label] = float(row["olink.NPX_norm"] or "nan")
        a, b, c, d = map(list, zip(*verify_pivot(records, values)))
        return (
            {"Disease": a, "Progression": b, "Sex": c},
            d,
            "Olink subject annotations linked by sample kit and subject codes.",
        )
    if k == "1794_main":
        with sqlite3.connect("file:" + src() + "?mode=ro&immutable=1", uri=True) as db:
            records = {
                s: (d, sex, tissue, donor)
                for s, d, sex, tissue, donor in db.execute(
                    "SELECT DISTINCT sample_id,disease,sex,tissue,subject_id FROM data_olink JOIN samples USING(sample_id) JOIN subjects USING(subject_id)"
                )
            }
            values = {
                (s, label): v
                for s, label, v in db.execute(
                    "SELECT sample_id,Assay||' · '||OlinkID||' · '||UniProt,NPX FROM data_olink WHERE Assay IN ("
                    + ",".join(["?"] * 12)
                    + ")",
                    [s.split(" · ")[0] for s in names[:12]],
                )
            }
        a, b, c, d = map(list, zip(*verify_pivot(records, values)))
        return (
            {"Disease": a, "Sex": b, "Tissue": c},
            d,
            "IBDome sample and subject tables linked by Olink sample ID.",
        )
    if k in ("1798_main", "1829_main"):
        rows = sheet(i=1829)
        assert next(rows)[:5] == ("Ref code", "disease", "age", "sex", "treated")
        data = list(rows)
        records = {r[0]: r[1:5] for r in data if r[0]}
        assert len(records) == len(data)
        if idx == 1798:
            proteins = sheet()
            ids = next(proteins)[3:]
            check([r[3:] for r in itertools.islice(proteins, 8)])
        else:
            ids = [r[0] for r in data]
            check(
                np.asarray(
                    [[np.nan if x == "NA" else x for x in r[5:13]] for r in data], dtype=float
                ).T
            )
        aligned = [records.get(t, (None,) * 4) for t in ids]
        fields = {
            "Disease": [r[0] for r in aligned],
            "Sex": [r[2] for r in aligned],
            "Treated": [str(r[3]) if r[3] in (0, 1) else None for r in aligned],
        }
        return (
            fields,
            ids,
            "ImmunAID supplementary spreadsheet 3, matched by reference code. Treated uses source codes 0 and 1.",
        )
    if k == "1805_main":
        with open(src("combined")) as f:
            m = csv.reader(f, delimiter="\t")
            cols = [
                (j, s.removesuffix(" Total Intensity"))
                for j, s in enumerate(next(m))
                if s.endswith(" Total Intensity")
            ]
            check([[r[j] for j, _ in cols] for r in itertools.islice(m, 10)])
        with open(src("MSstats")) as f:
            design = {
                r["Condition"] + "_" + r["BioReplicate"]: r["Condition"] for r in csv.DictReader(f)
            }
        return (
            {"Condition": [design[s] for _, s in cols]},
            [None] * n,
            "PXD026401 · MSstats conditions matched to total intensity columns by condition and biological replicate.",
        )
    if k == "1811_tot":
        with open(src("xls"), errors="replace") as f:
            for _ in range(47):
                next(f)
            counts = defaultdict(float)
            ids = set()
            for r in csv.DictReader(f, delimiter="\t"):
                v = r["MS/MS sample name"]
                name = r["Protein accession numbers"]
                if name and v:
                    ids.add(v)
                    if name in names[:12]:
                        counts[name, v] += float(r["Total spectrum count"])
        ids = sorted(ids)
        check([[counts.get((name, v), np.nan) for v in ids] for name in names[:12]])
        with open(src("csv")) as f:
            design = {
                r["Sample ID"].removeprefix("060416_Saliva_FASP ").removesuffix(".mgf"): r
                for r in csv.DictReader(f)
            }
        aligned = [design[s.split(" (F")[0]] for s in ids]
        return (
            {"Specimen": [r["sources"] for r in aligned]},
            [r["Patient"] for r in aligned],
            "PXD055509 · specimen and patient codes linked using Expriment_design.csv.",
        )
    if idx == 1812:
        rows = sheet("KEY_RA")
        assert next(rows)[:2] == ("Raw File Number", "Treatment")
        design = {str(a): b.split("-", 1) for a, b, _ in rows}
        with open(src("pg_matrix" if k.endswith("_pg") else "unique_genes_matrix")) as f:
            m = csv.reader(f, delimiter="\t")
            ids = [re.search(r"(\d+)_\d+[.]raw$", s)[1] for s in next(m)[-n:]]
            check([[v or "nan" for v in r[-n:]] for r in itertools.islice(m, 12)])
        return (
            {"Treatment": [design[v][1] for v in ids]},
            [design[v][0] for v in ids],
            "PXD061849 · KEY_RA.xlsx linked by raw file number. Technical runs are averaged within donor and treatment.",
        )
    if idx == 1817:
        rows = sheet("Table2", j=int(k[-1]))
        next(rows)
        ids = next(rows)[1:]
        labels = next(rows)[1:]
        check([r[1:] for r in itertools.islice(rows, 8)])
        return (
            {"Response": labels},
            ids,
            "PXD031595 · deposited treatment response labels from Table 2.",
        )
    if idx in (1807, 1810, 1818):
        if idx == 1807:
            z = zipfile.ZipFile(src())
            m = csv.reader(io.TextIOWrapper(z.open("txt/proteinGroups.txt")), delimiter="\t")
            h = next(m)
            a, b = h.index("Reverse"), h.index("Potential contaminant")
            rows = (r for r in m if r[a] != "+" and r[b] != "+")
            prefix = "LFQ intensity "
            group = r"(DM_P|HC|MDA5_N|MDA5_P|PM)_?\d+"
        else:
            rows = (
                sheet("Annotation")
                if idx == 1818
                else csv.reader(open(src("identified"), errors="replace"), delimiter="\t")
            )
            h = next(rows)
            prefix = "Intensity "
            group = r"(Control|ANCA)\d+" if idx == 1810 else r"(A|C|con)_\d+"
        cols = [
            (j, re.fullmatch(group, s[len(prefix) :])[1])
            for j, s in enumerate(h)
            if s and str(s).startswith(prefix)
        ]
        check(
            [
                [r[j] or "nan" if r[j] != 0 else 0 for j, _ in cols]
                for r in itertools.islice(rows, 8)
            ]
        )
        return (
            {"Source group": [s for _, s in cols]},
            [None] * n,
            "Group codes are the deposited intensity column prefixes. Their clinical meaning should be checked in the study.",
        )
    if idx in (1524, 1550, 1594, 1595, 1600, 1610, 1852, 1897):
        (r,) = [r for r in sources[idx] if r["file_id"].startswith(k.split("_a")[1])]
        path = r["path"]
        with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="utf-8-sig") as f:
            line = f.readline()
            delimiter = "\t" if "\t" in line else ","
            header = next(csv.reader([line], delimiter=delimiter))
            rows = list(itertools.islice(csv.reader(f, delimiter=delimiter), 12))
            if len(header) == len(rows[0]) - 1:
                header = ["ID"] + header
            js = [1 + j * (2 if idx in (1852, 1897) else 1) for j in range(n)]
            labels = [header[j] for j in js]
            assert len(set(labels)) == n
            check([[r[j] if r[j] not in ("NA", "", "NaN") else "nan" for j in js] for r in rows])
        fields, donors = match(info["project"], labels)
        return (
            fields,
            donors,
            "GEO supplemental matrix labels matched to sample annotations within the same series.",
        )
    return {}, [None] * n, ""
