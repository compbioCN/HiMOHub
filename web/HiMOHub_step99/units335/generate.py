"""Reconstruct study-local spatial units from GEO and verify the deployed key joins.

Only the de-identified table and audit material leave this directory. No expression
matrix is analysed. Never use an identifier outside the scope of its GEO study.
"""

import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict, Counter
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SECTIONS = ROOT / "HiMOHub_step30/spatial31/sections"
GRIDS = ROOT / "HiMOHub_step27/space25/private/grids"
STUDIES = ["GSE206391", "GSE202011", "GSE252545", "GSE277435", "GSE174647"]
EXPECTED = [(48, 12, 30807), (30, 14, 21982), (16, 8, 59178), (12, 7, 31636), (174, 17, 83256)]
SOURCE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
SKIN = "GSE206391_Preprocessed_data.h5"
BRAIN = "GSE174647_ST_spatial_coord_annotations_spots.csv.gz"
NAMES = {SKIN, BRAIN} | {k + "_series_matrix.txt.gz" for k in STUDIES}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def one(items):
    vals = set(items)
    require(
        len(vals) == 1 and not vals.intersection({"", None, "NA", "nan", "unknown"}),
        "Missing or ambiguous mapping",
    )
    return next(iter(vals))


def inputs():
    paths = {}
    with (ROOT / "HiMOHub_phase1/tables/manifest.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = row["name"]
            if name not in NAMES:
                continue
            p = Path(row["path"])
            require(name not in paths and p.stat().st_size == int(row["expected_bytes"]), name)
            require(row["projects"] == "GEO/" + name.partition("_")[0], name)
            paths[name] = p
    require(set(paths) == NAMES, "Missing deposited data")
    return paths


def series(path, keys, key="gsm"):
    standard = {
        "!Sample_title": "title",
        "!Sample_geo_accession": "gsm",
        "!Sample_organism_ch1": "organism",
    }
    data = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            field, *a = row
            if field == "!series_matrix_table_begin":
                break
            if field in standard:
                data[standard[field]] = a
            elif field == "!Sample_characteristics_ch1" and a[0].partition(":")[0] in keys:
                name = one(s.partition(":")[0] for s in a)
                require(name not in data, "Duplicate characteristic")
                data[name] = [s.partition(":")[2].strip() for s in a]
    require(set(data) == set(standard.values()) | set(keys), "Missing GEO characteristics")
    n = one(map(len, data.values()))
    require(one(data["organism"]) == "Homo sapiens" and len(set(data["gsm"])) == n, "GEO scope")
    rows = [dict(zip(data, values)) for values in zip(*data.values())]
    require(len({r[key] for r in rows}) == n, "Nonunique accession or title")
    return {r[key]: r for r in rows}


class Study:
    def __init__(self, k, fields, source_field, unit, site, note, by="gsm"):
        self.k = k
        self.project = "GEO/" + k
        name = k + "_series_matrix.txt.gz"
        self.geo = series(FILES[name], fields, by)
        self.proof = dict(
            url=SOURCE + k,
            sources=[name],
            donor_field=source_field,
            source_records=len(self.geo),
            unit=unit,
            note=note,
        )
        self.site = site
        self.rows = {}
        self.codes = defaultdict(dict)

    def code(self, prefix, raw):
        if raw is None:
            return None
        require(
            str(raw).strip() and str(raw).lower() not in ["na", "unknown", "nan"], "Missing code"
        )
        index = self.codes[prefix]
        return index.setdefault(raw, prefix + str(len(index) + 1).zfill(3))

    def add(
        self,
        sid,
        donor,
        condition,
        gsm,
        site=None,
        batch=None,
        slide=None,
        sample=None,
        replicate=None,
        replicate_group=None,
        region=None,
    ):
        m = META[sid]
        require(
            sid not in self.rows and m["project"] == self.project and m["condition"] == condition,
            sid,
        )
        require(m["id"] == sid and m["unit"] == "spots" and m["n"] > 0, sid)
        self.rows[sid] = dict(
            project=self.project,
            condition=condition,
            tissue=m["tissue"],
            donor=self.code("D", donor),
            site=site or self.site,
            batch=self.code("B", batch),
            slide=self.code("S", slide),
            sample=self.code("U", sample),
            region=self.code("R", region),
            replicate_group=self.code("T", replicate_group),
            replicate=replicate,
            source=gsm,
            n=m["n"],
            unit=self.proof["unit"],
        )

    def validate(self):
        ids = {sid for sid, m in META.items() if m["project"] == self.project}
        require(ids == set(self.rows), f"{self.k} incomplete platform coverage")
        counts = (len(ids), len(self.codes["D"]), sum(self.rows[i]["n"] for i in ids))
        require(counts == EXPECTED[STUDIES.index(self.k)], f"{self.k} totals changed")
        require(len({r["source"] for r in self.rows.values()}) == len(ids), "GSM reuse")
        for key in ["sample", "replicate_group", "region"]:
            owners = defaultdict(set)
            for row in self.rows.values():
                if row[key]:
                    owners[row[key]].add(row["donor"])
            require(all(len(o) == 1 for o in owners.values()), f"{key} shared across donors")
        self.proof.update(records=counts[0], donors=counts[1], spots=counts[2])


def h5_metadata(h, fields):
    values = {}
    digest = hashlib.sha256()
    for k in sorted(fields):
        arr = h["obs/" + k][:]
        if k in h["obs/__categories"]:
            cats = h["obs/__categories/" + k][:]
            require(arr.min() >= 0 and arr.max() < len(cats), "Missing categorical key")
            arr = cats.astype(str)[arr]
        # Logical field digest only. Do not reread the 1.6 GB expression matrix.
        digest.update(k.encode() + b"\0")
        digest.update(json.dumps(arr.tolist(), separators=(",", ":")).encode() + b"\0")
        values[k] = arr
    return values, digest.hexdigest()


def paired_skin():
    s = Study(
        "GSE206391",
        ["patient", "disease", "tissue type", "tissue"],
        "H5 obs/patient checked against GEO patient",
        "section",
        "Skin",
        "Each retained donor contributes two biopsy states with two deposited repeats per state. "
        "The GEO design covers 31 patients. The subset excludes multi-specimen capture areas "
        "and includes only 12 verified pairs. An object slide is not a sequencing batch.",
    )
    s.proof.update(
        sample_field="GEO duplicated biopsies and H5 obs/replicates",
        slide_field="H5 obs/object_slide",
        region_field="H5 obs/capture_area",
        replicate_field="GEO title rep 1 or 2",
        sample_type="biopsy",
        join="Ordered grid stem to H5 sample and the bracketed GEO title. "
        "Each retained XY, depth and feature count matches the archived grid.",
    )
    s.proof["sources"].append(SKIN)
    by_name = {}
    for row in s.geo.values():
        match = re.search(r", rep ([12]) \[([^\]]+)\]$", row["title"])
        if match:
            rep, stem = match.groups()
            require(stem not in by_name, "Duplicate title key")
            by_name[stem] = (row, int(rep))
    stems = []
    for p in sorted(GRIDS.glob("*.npz")):
        with np.load(p, allow_pickle=False) as grid:
            if str(grid["study"]) == s.k:
                require(str(grid["sec"]) == p.stem, "Grid mismatch")
                stems.append(p.stem)
    # The ordering is the explicit Step 30 extract30.section() rule, never an assumed pair order.
    fields = (
        "sample",
        "in_tissue",
        "patient",
        "biopsy_type",
        "replicates",
        "object_slide",
        "array_row",
        "array_col",
        "capture_area",
        "specimen",
    )
    with h5py.File(FILES[SKIN], "r") as h:
        obs, digest = h5_metadata(h, fields)
    s.proof.update(h5_obs_sha256=digest, h5_fields=sorted(fields))
    pairs = defaultdict(lambda: defaultdict(list))
    for i, stem in enumerate(sorted(stems), 1):
        sid = f"S206391-{i:02}"
        g, rep = by_name[stem]
        take = (obs["sample"] == stem) & (obs["in_tissue"] == 1)
        require(take.sum() == META[sid]["input"] and take.any(), sid)
        patient, kind, repgroup, slide, region, _ = [
            one(obs[f][take])
            for f in (
                "patient",
                "biopsy_type",
                "replicates",
                "object_slide",
                "capture_area",
                "specimen",
            )
        ]
        require(
            g["patient"] == patient and kind.lower() == g["tissue type"] and g["tissue"] == "skin",
            sid,
        )
        disease = g["disease"].capitalize()
        state = {"LESIONAL": "lesional", "NON LESIONAL": "nonlesional"}[kind]
        with (
            np.load(GRIDS / (stem + ".npz"), allow_pickle=False) as raw,
            np.load(SECTIONS / sid / "map.npz", allow_pickle=False) as mp,
        ):
            prior_key = hashlib.sha256((s.k + "|" + patient).encode()).hexdigest()[:16]
            require(str(raw["donor"]) == prior_key and len(raw["row"]) == META[sid]["n"], sid)
            xy = np.c_[raw["col"], raw["row"] * np.sqrt(3)] * 0.5
            np.testing.assert_allclose(mp["xy"], xy, atol=1e-6, rtol=0)
            np.testing.assert_array_equal(mp["depth"], raw["umi"])
            np.testing.assert_array_equal(mp["richness"], raw["det"])
            source_xy = set(zip(obs["array_row"][take], obs["array_col"][take]))
            require(
                len(source_xy) == take.sum() and set(zip(raw["row"], raw["col"])) <= source_xy, sid
            )
        s.add(
            sid,
            patient,
            disease + " · " + state,
            g["gsm"],
            slide=slide,
            region=region,
            sample=repgroup,
            replicate_group=repgroup,
            replicate=rep,
        )
        pairs[patient][state].append((disease, repgroup, rep))
    dx = Counter()
    for states in pairs.values():
        require(set(states) == {"lesional", "nonlesional"}, "Incomplete biopsy states")
        for records in states.values():
            require(
                len({v[1] for v in records}) == 1 and sorted(v[2] for v in records) == [1, 2],
                "Duplicate pair",
            )
        dx[one(v[0] for records in states.values() for v in records)] += 1
    require(
        dx == {"Psoriasis": 3, "Atopic dermatitis": 4, "Lichen planus": 5}
        and len(s.codes["U"]) == 24,
        "Paired counts changed",
    )
    s.proof["paired_donors"] = dict(dx)
    return s


def psoriatic_skin():
    s = Study(
        "GSE202011",
        ["individual", "disease state", "disease status", "sequencing run / batch", "tissue"],
        "GEO disease state + individual",
        "GEO record",
        "Skin",
        "Patient numbers restart within PsO and PsA. The publication confirms 11 patients, "
        "nine paired, and three controls. R labels and repeated sites do not establish "
        "separate donors or identify unique biopsies. The 30 GEO records and the "
        "publication analysis subset are different scopes.",
    )
    s.proof.update(
        batch_field="GEO sequencing run / batch",
        site_field="GEO title TRUNK or FA when provided",
        crosscheck="https://pmc.ncbi.nlm.nih.gov/articles/PMC10502701/",
        join="GSM equals the platform key. Disease namespace and individual are both required.",
    )
    paired = defaultdict(lambda: defaultdict(set))
    for sid, g in sorted(s.geo.items()):
        dx = {
            "Psoriasis (PsO)": "Psoriasis",
            "Psoriatic Arthritis (PsA)": "Psoriatic arthritis",
            "control": "Healthy",
        }[g["disease state"]]
        state = {"Lesional": "lesional", "Non-Lesional": "nonlesional", "Healthy": "healthy"}[
            g["disease status"]
        ]
        require(
            g["tissue"] == "Skin punch biopsy"
            and g["individual"]
            and g["individual"].lower() in g["title"].lower(),
            sid,
        )
        prefix = {"Psoriasis": "PSO ", "Psoriatic arthritis": "PSA ", "Healthy": "Healthy "}[dx]
        require(g["title"].startswith(prefix) and (dx == "Healthy") == (state == "healthy"), sid)
        site = re.search(r" - (FA|TRUNK)\b", g["title"])
        if dx == "Healthy":
            require(site, sid)
        condition = dx if state == "healthy" else dx + " · " + state
        s.add(
            sid,
            (dx, g["individual"]),
            condition,
            sid,
            site=site[1] if site else None,
            batch=g["sequencing run / batch"],
        )
        paired[dx][state].add(s.rows[sid]["donor"])
    dx_counts = {
        dx: len(v["lesional"] & v["nonlesional"]) for dx, v in paired.items() if dx != "Healthy"
    }
    require(
        dx_counts == {"Psoriasis": 5, "Psoriatic arthritis": 4}
        and len(paired["Healthy"]["healthy"]) == 3,
        "Skin donor totals changed",
    )
    s.proof["paired_donors"] = dx_counts
    return s


def duodenum():
    s = Study(
        "GSE252545",
        ["tissue", "study subject_id", "disease state"],
        "GEO study subject_id",
        "slide area",
        "Duodenum",
        "Two slide areas per subject. No distinct biopsy or batch "
        "identifiers are inferred from slides. Treated and active disease involve different subjects.",
    )
    s.proof.update(
        slide_field="GEO title SlideN",
        region_field="GEO slide and area from title",
        join="GSM equals the platform key.",
    )
    for sid, g in sorted(s.geo.items()):
        area = re.fullmatch(r"(Slide\d+)_([A-D])", g["title"])
        require(area and g["tissue"] == "duodenum endoscopic biopsy", sid)
        s.add(sid, g["study subject_id"], g["disease state"], sid, slide=area[1], region=g["title"])
    for donor in s.codes["D"].values():
        records = [v for v in s.rows.values() if v["donor"] == donor]
        require(
            len(records) == 2
            and len({r["slide"] for r in records}) == 2
            and len({r["condition"] for r in records}) == 1,
            "Duodenum repeats",
        )
    return s


def ms_lesions():
    s = Study(
        "GSE277435",
        ["tissue", "case id", "tissue pathology"],
        "GEO case id",
        "section",
        "Brain",
        "Tissue pathology varies within cases. Multiple slices can represent the same "
        "pathology. A pathology label is not a tissue block identifier.",
    )
    s.proof.update(join="GSM equals the platform key. Conditions retain GEO spelling.")
    for sid, g in sorted(s.geo.items()):
        require(g["tissue"] == "brain", sid)
        s.add(sid, g["case id"], g["tissue pathology"], sid)
    return s


def cortex():
    s = Study(
        "GSE174647",
        ["tissue", "disease state", "ChIP", "well"],
        "spot table donor_pseud",
        "chip well",
        "Brain cortex",
        "Chip wells are spatial regions, not independent patients. "
        "The platform retains 174 wells in 36 donor-specific tissue blocks. Its 17 donors "
        "are a subset of the study. Chip identity is not a sequencing batch.",
        by="title",
    )
    s.proof["sources"].append(BRAIN)
    s.proof.update(
        sample_field="spot table donor_pseud + block",
        sample_type="tissue block",
        slide_field="GEO ChIP matched to spot table chip",
        region_field="chip + well",
        join="Ordered spot id to CTX index. GEO title, chip, well, disease state and "
        "all retained spot coordinates, counts and feature counts checked.",
    )
    raw = defaultdict(list)
    with gzip.open(FILES[BRAIN], "rt") as f:
        for row in csv.DictReader(f):
            raw[row["id"]].append(row)
    # Keep the original sorted index across omitted wells, as in more30.brain().
    for i, (tag, rows) in enumerate(sorted(raw.items()), 1):
        sid = f"CTX-{i:03}"
        if sid not in META:
            continue
        g = s.geo[tag]
        donor, block, chip, well, group = [
            one(r[key] for r in rows) for key in ("donor_pseud", "block", "chip", "well", "group")
        ]
        require(
            (chip, well, group, "brain cortex")
            == (g["ChIP"], g["well"], g["disease state"], g["tissue"]),
            sid,
        )
        m = META[sid]
        require(len(rows) == m["input"] and m["minimum"] == [100, 50], sid)
        points = {
            (float(r["x"]), float(r["y"])): (
                float(r["nCount_spatial"]),
                float(r["nFeature_spatial"]),
            )
            for r in rows
        }
        require(len(points) == len(rows), sid)
        retained = {xy: v for xy, v in points.items() if v[0] >= 100 and v[1] >= 50}
        with np.load(SECTIONS / sid / "map.npz", allow_pickle=False) as mp:
            deployed = {
                tuple(x): (count, genes)
                for x, count, genes in zip(mp["xy"], mp["depth"], mp["richness"], strict=True)
            }
            require(len(deployed) == m["n"] == len(mp["xy"]) and retained == deployed, sid)
        s.add(
            sid,
            donor,
            {"HI": "Control", "MS": "Multiple sclerosis"}[group],
            g["gsm"],
            sample=(donor, block),
            slide=chip,
            region=(chip, well),
        )
    require(
        len(s.codes["U"]) == len(s.codes["S"]) == 36 and len(s.codes["R"]) == 174, "Cortex counts"
    )
    return s


def write_tsv(path, table):
    with path.open("w", encoding="utf-8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(table)


def export(studies):
    payload = {"schema": 1, "sections": {}, "studies": {}}
    summary = []
    for study in studies:
        study.validate()
        payload["sections"].update(study.rows)
        payload["studies"][study.project] = study.proof
        grouped = defaultdict(list)
        for row in study.rows.values():
            grouped[row["condition"]].append(row)
        for cond, rows in [("ALL", list(study.rows.values())), *sorted(grouped.items())]:

            def count(key):
                unique = {r[key] for r in rows if r[key]}
                return len(unique) if unique else ""

            summary.append(
                dict(
                    project=study.project,
                    condition=cond,
                    records=len(rows),
                    record_type=study.proof["unit"],
                    donors=count("donor"),
                    sample_type=study.proof.get("sample_type", ""),
                    samples=count("sample"),
                    slides_or_chips=count("slide"),
                    regions=count("region"),
                    explicit_batches=count("batch"),
                    spots=sum(r["n"] for r in rows),
                )
            )
        print(study.k, study.proof["records"], study.proof["donors"], study.proof["spots"])
    payload["checksums"] = {name: sha(p) for name, p in FILES.items() if name != SKIN}
    output = HERE / "mapping.json"
    output.write_text(
        json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
    )
    write_tsv(HERE / "summary.tsv", summary)
    artifacts = [HERE / "generate.py", output, HERE / "summary.tsv"]
    (HERE / "SHA256SUMS").write_text("".join(f"{sha(p)}  {p.name}\n" for p in artifacts))


if __name__ == "__main__":
    FILES = inputs()
    META = {p.parent.name: json.loads(p.read_text()) for p in SECTIONS.glob("*/meta.json")}
    export([paired_skin(), psoriatic_skin(), duodenum(), ms_lesions(), cortex()])
