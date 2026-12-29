"""Reconstruct donor relations from deposited metadata. Never infer identity from demographics."""

import csv
import gzip
import hashlib
import io
import json
import re
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np
import openpyxl

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
MAN = ROOT / "HiMOHub_phase1/tables/manifest.tsv"
SEC = ROOT / "HiMOHub_step30/spatial31/sections"
GLAND = ROOT / "HiMOHub_phase3_final/multi/gland_donors.tsv"
ARCH = D.parent / "audit325/reference.json"
BASE = D.parent / "units335/mapping.json"
CODE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(name, rows):
    with (D / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def one(items):
    z = set(items)
    need(
        len(z) == 1 and not z.intersection({"", None, "NA", "unknown"}), "Ambiguous public metadata"
    )
    return next(iter(z))


def study_link(project):
    src, key = project.split("/")
    return {
        "GEO": CODE,
        "ArrayExpress": "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/",
        "CELLxGENE": "https://cellxgene.cziscience.com/collections/",
        "HCA": "https://explore.data.humancellatlas.org/projects/",
        "BioImage Archive": "https://www.ebi.ac.uk/biostudies/bioimages/studies/",
    }[src] + key


def inputs():
    sys.path.insert(0, str(ROOT / "HiMOHub_step30/spatial30"))
    from spatial_service30 import conditions

    a = json.loads(ARCH.read_text())
    base = json.loads(BASE.read_text())["sections"]
    pr = defaultdict(dict)
    meta = {}
    for i, r in a.items():
        if i in base:
            continue
        m = json.loads((SEC / i / "meta.json").read_text())
        m["condition"] = conditions(m["condition"])
        need(
            all(
                m[k] == r[k]
                for k in ("id", "project", "tissue", "platform", "condition", "unit", "n")
            ),
            i,
        )
        pr[r["project"]][i] = r
        meta[i] = m
    files = defaultdict(list)
    with MAN.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["projects"] in pr:
                files[row["projects"]].append(row)
    need(set(pr) == set(files) and len(pr) == 47 and len(meta) == 418, "S325 and S335 scope")
    return pr, meta, files


def path(row):
    p = Path(row["path"])
    need(p.stat().st_size == int(row["expected_bytes"]), row["file_id"])
    return p


def file(project, suffix):
    (r,) = [r for r in files[project] if r["name"].endswith(suffix)]
    return path(r)


class Study:
    def __init__(self, project, kind, field, unit, note, sample=""):
        self.project = project
        self.codes = defaultdict(dict)
        self.proof = dict(
            url=study_link(project),
            basis=kind,
            donor_field=field,
            unit=unit,
            sample_type=sample,
            note=note,
        )
        self.rows = {}

    def code(self, key, raw):
        if raw is None:
            return None
        need(
            str(raw).strip().lower() not in ("", "n/a", "na", "nan", "unknown", "pooled")
            and "||" not in str(raw),
            self.project,
        )
        codes = self.codes[key]
        return codes.setdefault(raw, key + str(len(codes) + 1).zfill(3))

    def add(self, i, raw, source, condition, sample=None, site=None):
        r = pr[self.project][i]
        need(i not in self.rows and condition == r["condition"] and source and raw is not None, i)
        self.rows[i] = {
            k: r[k] for k in ("project", "condition", "tissue", "platform", "unit", "n", "panel")
        }
        self.rows[i].update(
            donor=self.code("D", raw),
            sample=self.code("U", sample),
            source=source,
            site=site or r["tissue"],
        )

    def commit(self, donors):
        need(
            self.rows.keys() == pr[self.project].keys() and self.project not in payload["studies"],
            self.project,
        )
        need(len(self.codes["D"]) == donors, self.project + " donor count changed")
        self.proof.update(donors=donors, records=len(self.rows))
        payload["studies"][self.project] = self.proof
        payload["sections"].update(self.rows)


def read_geo(project):
    p = file(project, "_series_matrix.txt.gz")
    cols = {}
    design = {}
    names = set()
    with gzip.open(p, "rt", encoding="utf8") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            k, *cells = row
            if k == "!series_matrix_table_begin":
                break
            if k in ("!Series_overall_design", "!Series_summary"):
                design[k] = " ".join(cells)
            if k in ("!Sample_geo_accession", "!Sample_title", "!Sample_organism_ch1"):
                cols[k] = cells
            if k == "!Sample_characteristics_ch1":
                names.update(x.partition(":")[0] for x in cells if ":" in x)
                name = cells[0].partition(":")[0]
                if name in ("patient id", "disease", "condition") and all(
                    c.startswith(name + ": ") for c in cells
                ):
                    cols[name] = [c.partition(": ")[2] for c in cells]
    need(set(cols["!Sample_organism_ch1"]) == {"Homo sapiens"}, project)
    rows = {
        v["!Sample_geo_accession"]: v
        for v in (dict(zip(cols, vals)) for vals in zip(*cols.values(), strict=True))
    }
    need(len(rows) == len(cols["!Sample_geo_accession"]), project)
    ledger[project] = dict(
        metadata=p.name,
        sha256=sha(p),
        source_rows=len(rows),
        key=" | ".join(
            sorted(k for k in names if re.search(r"patient|donor|individual|case id", k, re.I))
        ),
    )
    return rows, design


def geo(p):
    rows, design = read_geo(p)
    k = p.split("/")[-1]
    if k == "GSE314158":
        need(len(rows) == 134 and len({r["patient id"] for r in rows.values()}) == 9, k)
    if k not in ["GSE228972", "GSE285226", "GSE306374", "GSE306881", "GSE335624", "GSE339323"]:
        return
    need(rows.keys() == pr[p].keys(), k)
    for i in rows:
        need(any(v["name"].startswith(i + "_") for v in files[p]), i)
    plan = design["!Series_overall_design"]
    if k == "GSE228972":
        need("two active Psoriatic Arthritis patient and two healthy individuals" in plan, k)
        s = Study(
            p,
            "Patient identifier",
            "GEO Sample title and study design",
            "GEO record",
            "The deposited titles give explicit patient codes for all four synovial records.",
        )
        for i, r in rows.items():
            m = re.fullmatch(
                r"Patient (A[1-4]) (active psoriatic arthritis|healthy) synovial spatial transcriptomics",
                r["!Sample_title"],
            )
            need(m and m[2].removeprefix("active ") == r["disease"], i)
            s.add(i, m[1], i, r["disease"].capitalize())
        s.commit(4)
    if k == "GSE285226":
        need(
            "1 patient with juvenile dermatomyositis and 1 patient with adult dermatomyositis"
            in plan,
            k,
        )
        s = Study(
            p,
            "One person per stated condition",
            "GEO Overall design and disease",
            "GEO record",
            "The design explicitly states one adult and one juvenile patient. One record per group.",
        )
        for i, r in rows.items():
            need(r["!Sample_title"] == "Muscle, " + r["disease"], i)
            s.add(i, r["disease"], i, r["disease"])
        s.commit(2)
    if k == "GSE306374":
        need("two ulcerative colitis patients" in plan, k)
        s = Study(
            p,
            "Patient identifier",
            "GEO Sample title and study design",
            "GEO record",
            "Each record includes ileal and colonic biopsy tissue from one person. The sites are not separable here.",
        )
        for i, r in rows.items():
            match = re.match(
                r"Ulcerative colitis patient ([12]) - terminal ileum biopsy, and (sigmoid colon|rectum) biopsy ",
                r["!Sample_title"],
            )
            need(match, i)
            s.add(i, match[1], i, "Ulcerative colitis", site="Terminal ileum and " + match[2])
        s.commit(2)
    if k == "GSE306881":
        s = Study(
            p,
            "Patient identifier",
            "GEO Sample title",
            "GEO record",
            "The deposited section titles carry distinct patient numbers.",
        )
        for i, r in rows.items():
            m = re.fullmatch("Inflamed_small_intestine_Patient([12])", r["!Sample_title"])
            need(m, i)
            s.add(i, m[1], i, "Crohn disease")
        s.commit(2)
    if k == "GSE335624":
        need(
            "two lesional skin biopsies obtained from a patient with atopic dermatitis"
            in design["!Series_summary"],
            k,
        )
        s = Study(
            p,
            "Single person in study",
            "GEO Summary and condition",
            "GEO record",
            "Two different lesional biopsies from one person were deposited together.",
        )
        for i, r in rows.items():
            need("an erythematous lesion and a prurigo nodule" in r["condition"], i)
            s.add(i, "only", i, "Atopic dermatitis · pretreatment")
        s.commit(1)
    if k == "GSE339323":
        need("from one patient with UC" in plan and "less inflamed" in plan, k)
        s = Study(
            p,
            "Single person in study",
            "GEO Overall design and Sample title",
            "GEO record",
            "Both regions belong to one patient. The study describes the noninf region as less inflamed.",
        )
        for i, r in rows.items():
            title = r["!Sample_title"]
            tag = {"UC1_inf": "inflamed", "UC1_noninf": "non-inflamed"}[title]
            need(any(f["name"] == i + "_" + title + "_cell_feature_matrix.h5" for f in files[p]), i)
            s.add(i, "only", i, "Ulcerative colitis · " + tag)
        s.commit(1)


def grid(i, contents):
    lines = csv.reader(io.StringIO(contents.decode()))
    xy = {(int(r[3]), int(r[2])) for r in lines if r[1] == "1"}
    # Several Visium masks contain all retained coordinates of a smaller mask.
    # Resolve via the deposited file key and require the original in-tissue count.
    peers = pr[meta[i]["project"]]
    need([j for j in peers if meta[j]["input"] == len(xy)] == [i], i)
    with np.load(SEC / i / "map.npz", allow_pickle=False) as m:
        cols = m["xy"][:, 0] * 2
        rows = m["xy"][:, 1] * 2 / np.sqrt(3)
        need(np.allclose(cols, np.rint(cols)) and np.allclose(rows, np.rint(rows)), i)
        pts = set(zip(np.rint(cols).astype(int), np.rint(rows).astype(int)))
        need(len(pts) == meta[i]["n"] and pts <= xy, i)


def array(p):
    src = file(p, ".sdrf.txt")
    with src.open() as f:
        head, *rows = list(csv.reader(f, delimiter="\t"))
    ledger[p] = dict(
        metadata=src.name, sha256=sha(src), source_rows=len(rows), key="Characteristics[individual]"
    )
    col = head.index("Characteristics[individual]")
    if p.endswith("17297"):
        need({r[col] for r in rows} == {"human whole skin section"}, p)
        return
    gef = p.endswith("17162")
    s = Study(
        p,
        "Individual identifier",
        "ArrayExpress SDRF Characteristics[individual]",
        "slide area" if gef else "section",
        "The original gene panels differ. Each panel is kept separate."
        if gef
        else "The public archive name joins each endometrial section to one SDRF individual.",
    )
    ext = ".gef" if gef else ".zip"
    for j, f in enumerate([v for v in files[p] if v["name"].endswith(ext)], 1):
        refs = [(k, r) for k, r in enumerate(rows, 2) if f["name"] in r]

        def get(name):
            return one(r[head.index("Characteristics[" + name + "]")] for _, r in refs)

        need(get("organism") == "Homo sapiens", p)
        cond = get("disease").capitalize()
        i = "STEREO-" + str(j) if gef else "E-MTAB-14058-" + str(j)
        if gef:
            with h5py.File(path(f), "r") as h:
                x = h["geneExp/bin1/expression"]
                need(x.attrs["resolution"][0] == 500, i)
                pts = np.unique(np.column_stack((x["x"] // 200, x["y"] // 200)), axis=0)
            with np.load(SEC / i / "map.npz", allow_pickle=False) as m:
                need(
                    len(pts) == meta[i]["input"]
                    and set(map(tuple, m["xy"])) <= set(map(tuple, pts)),
                    i,
                )
        else:
            if cond == "Normal":
                cond = "Healthy"
            with zipfile.ZipFile(path(f)) as z:
                positions = [
                    x
                    for x in z.namelist()
                    if x.endswith("tissue_positions_list.csv") and "__MACOSX" not in x
                ]
                grid(i, z.read(one(positions)))
        s.add(i, get("individual"), "SDRF rows " + ",".join(str(k) for k, _ in refs), cond)
    s.commit(2 if gef else 4)


def hca(p):
    src = file(p, ".xlsx")
    wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
    sheets = {
        k: list(wb[k].values)
        for k in (
            "Donor organism",
            "Specimen from organism",
            "Imaged specimen",
            "Analysis file",
            "Image file",
        )
    }
    wb.close()
    ledger[p] = dict(
        metadata=src.name,
        sha256=sha(src),
        source_rows=sum(bool(r[1]) for r in sheets["Donor organism"][4:]),
        key="donor_organism.biomaterial_core.biomaterial_id",
    )

    def join(sheet, parent):
        rows = sheets[sheet]
        key = rows[3].index(parent + ".biomaterial_core.biomaterial_id")
        out = {}
        for i, r in enumerate(rows[4:], 5):
            if not r[1] or not r[key]:
                continue
            need(r[1] not in out, sheet)
            out[r[1]] = (r[key], i)
        return out

    specimens = join("Specimen from organism", "donor_organism")
    images = join("Imaged specimen", "specimen_from_organism")
    donor = {r[1]: r for r in sheets["Donor organism"][4:] if r[1]}
    brain = p.startswith("HCA/4c8e")
    selected = "Analysis file" if brain else "Image file"
    coords = join(selected, "imaged_specimen")
    s = Study(
        p,
        "Donor identifier",
        "HCA image, specimen and donor biomaterial IDs",
        "section",
        "The HCA workbook links each mapped image through one specimen to one human donor.",
        "specimen",
    )
    for j, f in enumerate((v for v in files[p] if "positions" in v["name"]), 1):
        i = "BRAIN-" + str(j).zfill(2) if brain else f["name"].partition("_")[0]
        if i not in pr[p]:
            continue
        image, idx = coords[f["name"]]
        spec, sp_row = images[image]
        d, donor_row = specimens[spec]
        need(d in donor and donor[d][5] == "Homo sapiens", i)
        if brain:
            cond = {"Multiple Sclerosis": "Multiple sclerosis", "Normal": "Control"}[donor[d][13]]
        else:
            need(image == i, i)
            cond = "Liver tissue"
        buf = path(f).read_bytes()
        grid(i, gzip.decompress(buf) if f["name"].endswith(".gz") else buf)
        s.add(i, d, selected + " row " + str(idx), cond, sample=spec)
    s.commit(18 if brain else 4)


def cellxgene(p):
    (item,) = files[p]
    fp = path(item)
    with GLAND.open() as f:
        relevant = [
            (j, r)
            for j, r in enumerate(
                r for r in csv.DictReader(f, delimiter="\t") if r["status"] == "case"
            )
            if r["project"] == p
        ]
    s = Study(
        p,
        "Donor identifier",
        "CELLxGENE H5AD obs/donor_id",
        "donor grid",
        "Retained primary labial gland positions were verified against the deposited donor field and count matrix.",
    )
    digest = hashlib.sha256()
    with h5py.File(fp, "r") as h:
        x = h["X"]
        need(x.attrs["encoding-type"] == "csr_matrix", p)

        def get(k):
            v = h["obs/" + k]
            if isinstance(v, h5py.Group):
                codes = v["codes"][:]
                vals = np.where(codes < 0, "", v["categories"].asstr()[:][codes])
            else:
                vals = v[:]
            digest.update(
                k.encode()
                + b"\0"
                + json.dumps(vals.tolist(), separators=(",", ":")).encode()
                + b"\0"
            )
            return vals

        ids = get("donor_id")
        st = get("in_tissue") == 1
        tissue = get("tissue")
        disease = get("disease")
        primary = get("is_primary_data")
        rows, cols = get("array_row"), get("array_col")
        ptr = x["indptr"][:].astype("i8")
        ledger[p] = dict(
            metadata=fp.name,
            sha256="",
            source_rows=len(ids),
            key="obs/donor_id",
            metadata_sha256=digest.hexdigest(),
        )
        for j, z in relevant:
            i = "SG-" + str(j).zfill(2)
            need(z["file_id"] == item["file_id"], i)
            raw = one(
                k
                for k in set(ids[st])
                if hashlib.sha256(("gland|" + k).encode()).hexdigest()[:16] == z["donor"]
            )
            take = (ids == raw) & st
            need(
                one(tissue[take]) == "labial gland"
                and one(disease[take]) == "Sjogren syndrome"
                and primary[take].all(),
                i,
            )
            need(take.sum() == int(z["tissue_spots"]) and meta[i]["n"] == int(z["qc"]), i)
            lookup = {(int(rows[idx]), int(cols[idx])): idx for idx in np.flatnonzero(take)}
            need(len(lookup) == take.sum(), i)
            with np.load(SEC / i / "map.npz", allow_pickle=False) as m:
                c = m["xy"][:, 0] * 2
                r = m["xy"][:, 1] * 2 / np.sqrt(3)
                need(np.allclose(c, np.rint(c)) and np.allclose(r, np.rint(r)), i)
                names = list(zip(np.rint(r).astype(int), np.rint(c).astype(int)))
                need(len(set(names)) == meta[i]["n"] and set(names) <= lookup.keys(), i)
                ix = np.array([lookup[pair] for pair in names], dtype=int)
                need(np.array_equal(ptr[ix + 1] - ptr[ix], m["richness"]), i)
                # Read just the retained positions from the original sparse count matrix.
                depth = np.array([x["data"][ptr[t] : ptr[t + 1]].sum(dtype="f8") for t in ix])
                need(np.array_equal(depth, m["depth"]), i)
            s.add(i, raw, fp.stem, "Sjögren disease")
    s.commit(len(relevant))


def bioimage(p):
    rows = [v for v in files[p] if v["name"] == "experiment.xenium"]
    need(len(rows) == len(pr[p]) == 130, p)
    sha = hashlib.sha256()
    for v in rows:
        raw = path(v).read_bytes()
        sha.update(raw)
        need(
            not any(
                re.search("donor|patient|individual|subject|case_id", k, re.I)
                for k in json.loads(raw)
            ),
            p,
        )
    ledger[p] = dict(
        metadata="experiment.xenium", source_rows=130, metadata_sha256=sha.hexdigest(), key=""
    )


def inspect():
    global pr, meta, files, payload, ledger
    pr, meta, files = inputs()
    payload = dict(schema=1, studies={}, sections={})
    ledger = {}
    for p in sorted(pr):
        {
            "ArrayExpress": array,
            "GEO": geo,
            "HCA": hca,
            "CELLxGENE": cellxgene,
            "BioImage Archive": bioimage,
        }[p.partition("/")[0]](p)
    print(
        "linked",
        len(payload["studies"]),
        len(payload["sections"]),
        sum(x["donors"] for x in payload["studies"].values()),
    )


GAPS = {
    "E-MTAB-17297": "The SDRF individual field contains the same tissue description in every row.",
    "S-BIAD3788": "The 130 Xenium experiment descriptors lack an explicit individual key. Run, slide and region names cannot establish identity.",
    "GSE206621": "Technical replicates are labeled without a validated person key.",
    "GSE210037": "The metadata give sample and tissue labels. A cross-tissue person key was not established.",
    "GSE232734": "Sample identifiers and disease status do not establish individual identity.",
    "GSE234713": "Biopsy site and phenotype are present. The source series does not map each biopsy to a person.",
    "GSE249729": "Sample labels across disease and control records do not establish donor identity.",
    "GSE264334": "No explicit single-person assignment was found in the GEO series.",
    "GSE277348": "Tissue composites require a region-to-person map.",
    "GSE277441": "The design describes cross-sections per donor but a verified FOV-to-donor join is missing.",
    "GSE283625": "The platform uses sample codes. No explicit key matching those codes to the patient titles was verified.",
    "GSE283945": "The series includes slides with multiple tissue sections. Clinical labels cannot identify the donor.",
    "GSE291389": "Only two of three series records are retained. Tissue status cannot identify individual donors.",
    "GSE294965": "Biopsy-level units are distributed across slides. A direct biopsy-to-patient key was not established.",
    "GSE297924": "The study describes six people. The retained records cannot be linked individually from the available series fields.",
    "GSE302569": "The two regions are labeled by stricture status. A shared person is not documented.",
    "GSE310162": "Phenotype and technical/sample codes lack a validated person-level link.",
    "GSE313006": "The four microarrays contain cores from multiple participants. A section cannot represent one donor.",
    "GSE314158": "134 deposited fields of view have nine patient IDs. The platform combines observations into one record.",
    "GSE318039": "Phenotype, record number and batch cannot establish whether a donor recurs.",
    "GSE326094": "A retained skin record lacks an explicit person-level assignment.",
    "GSE333244": "The series combines assays. A direct person-to-retained-region join was not established.",
    "GSE347797": "Publication sample annotations and numerical replicates lack an explicit donor key.",
    "GSE347958": "Specimen titles and panel codes cannot identify repeated donors reliably.",
    "GSE348638": "The study reports five donors and five samples. The individual-to-record join is not explicit.",
    "GSE349189": "Acquisition regions include tissue arrays. A region may contain multiple people.",
}


def export():
    panels = json.loads((D.parent / "across253/panels.json").read_text())
    report = []
    rows = []
    for p, records in sorted(pr.items()):
        k = p.split("/")[-1]
        proof = payload["studies"].get(p)
        need(bool(proof) == (k not in GAPS), p)
        need(all(panels[i] == r["panel"] for i, r in records.items()), p)
        if proof:
            proof.update(metadata=ledger[p]["metadata"])
        row = dict(
            project=p,
            records=len(records),
            matched_panels=len(
                {
                    tuple(r[k] for k in ("tissue", "platform", "unit", "panel"))
                    for r in records.values()
                }
            ),
            mapped=int(bool(proof)),
            study_donors=proof["donors"] if proof else "",
            basis=proof["basis"] if proof else "",
            donor_field=proof["donor_field"] if proof else ledger[p]["key"],
            details=proof["note"] if proof else GAPS[k],
            url=study_link(p),
        )
        row.update(
            {
                k: ledger[p].get(k, "")
                for k in ("source_rows", "metadata", "sha256", "metadata_sha256")
            }
        )
        report.append(row)
    for i, r in sorted(payload["sections"].items()):
        rows.append(dict(section=i, **r))
    expected = {"projects": 21, "records": 61, "donors": 58}
    need(
        dict(
            projects=len(payload["studies"]),
            records=len(rows),
            donors=sum(r["donors"] for r in payload["studies"].values()),
        )
        == expected,
        "Unexpected source changes",
    )
    write("audit.tsv", report)
    write("sources.tsv", rows)
    (D / "mapping.json").write_text(
        json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"
    )
    print(
        "PASS",
        len(report),
        "projects,",
        len(GAPS),
        "unresolved",
        sum(r["records"] for r in report if not r["mapped"]),
        "records",
    )
    print("evidence", dict(Counter(s["basis"] for s in payload["studies"].values())))


if __name__ == "__main__":
    inspect()
    export()
