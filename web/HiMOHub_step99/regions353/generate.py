"""Validate each BioImage Archive Xenium region against its deposited files and raw cell matrix."""

import csv
import json
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import h5py
import numpy as np
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
PROJECT = "BioImage Archive/S-BIAD3788"
CATALOG = "https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD3788"
LINK = "https://cellatlas.io/studies/spatial-skin-atlas"
S = ROOT / "HiMOHub_step30/spatial31/sections"
M = ROOT / "HiMOHub_phase1/tables/manifest.tsv"
J = ROOT / "HiMOHub_step30/spatial31/joins.tsv"
BIO = ROOT / "HiMOHub_step44/meta/cache/S-BIAD3788"
REF = D.parent / "audit325/reference.json"


def check(ok, key):
    if not ok:
        raise ValueError(key)


def write(name, rows):
    with (D / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def nodes(root):
    if isinstance(root, list):
        for v in root:
            yield from nodes(v)
    if isinstance(root, dict):
        if "type" in root:
            yield root
        for v in root.values():
            yield from nodes(v)


def archive():
    z = json.loads(BIO.read_text())
    check(z["accno"] == "S-BIAD3788", "Study mismatch")
    content = {v["name"]: v["value"] for v in z["section"]["attributes"]}
    check(
        "multiple sections" in content["Description"] and LINK in content["Description"],
        "Source changed",
    )
    (component,) = [
        c
        for c in nodes(z)
        if c["type"] == "Study Component"
        and any(
            a["name"] == "File List" and a["value"] == "xenium_files.json" for a in c["attributes"]
        )
    ]
    linked = defaultdict(list)
    for assoc in nodes(component):
        if assoc["type"] != "Associations":
            continue
        fields = {a["name"]: a["value"] for a in assoc["attributes"]}
        check(
            set(fields) == {"Specimen", "Biosample", "Image acquisition"} and "files" not in assoc,
            "New metadata keys found",
        )
        linked[fields["Specimen"]].append(fields["Biosample"])
    check(
        len(linked) == 24
        and sum(map(len, linked.values())) == 58
        and sum(len(set(v)) > 1 for v in linked.values()) == 20,
        "Recheck study-level links",
    )
    print(
        "BioStudies",
        len(linked),
        "specimen labels,",
        sum(map(len, linked.values())),
        "associations, 20 with multiple statuses",
    )


def path(item):
    p = Path(item["path"])
    check(p.stat().st_size == int(item["expected_bytes"]), item["file_id"])
    return p


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def files():
    folder = defaultdict(dict)
    byid = {}
    with M.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["projects"] != PROJECT or r["name"] not in {
                "experiment.xenium",
                "cell_feature_matrix.h5",
                "cells.parquet",
                "gene_panel.json",
            }:
                continue
            root, name = r["url"].rsplit("/", 1)
            check(
                root.startswith("https://www.ebi.ac.uk/biostudies/files/S-BIAD3788/")
                and name == r["name"]
                and name not in folder[root],
                name,
            )
            folder[root][name] = r
            byid[r["file_id"]] = root
    with J.open() as f:
        existing = list(csv.DictReader(f, delimiter="\t"))
    check(len(existing) == len(folder) == 130 and len(byid) == 520, "Raw file inventory")
    seen = set()
    for r in sorted(existing, key=lambda x: x["section"]):
        root = byid[r["matrix_key"]]
        check(root == byid[r["positions_key"]] and root not in seen, root)
        seen.add(root)
        bundle = folder[root]
        check(
            bundle["cell_feature_matrix.h5"]["file_id"] == r["matrix_key"]
            and bundle["cells.parquet"]["file_id"] == r["positions_key"],
            r["section"],
        )
        yield r["section"], bundle, int(r["retained"])


def validate(sid, bundle, retained, ref):
    base = S / sid
    meta = json.loads((base / "meta.json").read_text())
    raw = {k: path(v) for k, v in bundle.items()}
    ex = json.loads(raw["experiment.xenium"].read_text())
    check(
        all(
            meta[k] == ref[k]
            for k in ("id", "project", "n", "condition", "platform", "unit", "tissue")
        ),
        sid,
    )
    check(
        meta["project"] == PROJECT
        and meta["tissue"] == "Skin"
        and meta["unit"] == "cells"
        and meta["platform"] == "Xenium"
        and meta["minimum"] == [10, 5]
        and meta["n"] == retained
        and ex["panel_organism"] == "Human",
        sid,
    )
    check(
        all(
            ex.get(k)
            for k in (
                "region_name",
                "slide_id",
                "experiment_uuid",
                "cassette_uuid",
                "roi_uuid",
                "analysis_uuid",
                "well_uuid",
            )
        ),
        sid,
    )
    data = (
        pq.read_table(
            raw["cells.parquet"],
            columns=["cell_id", "x_centroid", "y_centroid", "transcript_counts"],
            use_threads=False,
        )
        .to_pandas()
        .set_index("cell_id")
    )
    with h5py.File(raw["cell_feature_matrix.h5"], "r") as h:
        m = h["matrix"]
        b = m["barcodes"].asstr()[:]
        check(
            data.index.is_unique
            and len(data) == len(b) == len(set(b)) == meta["input"] == ex["num_cells"],
            sid,
        )
        data = data.loc[b]
        mat = csr_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:][::-1])
        )
        keep = m["features/feature_type"].asstr()[:] == "Gene Expression"
        genes = m["features/name"].asstr()[:][keep]
    check(len(genes) == meta["genes"] and meta["omitted"] == 0, sid)
    check(np.array_equal(genes, np.load(base / "genes.npy", allow_pickle=False)), sid)
    mat = mat[:, keep].tocsr()
    mat.eliminate_zeros()
    mat.sum_duplicates()
    depth = mat.sum(axis=1).A1
    rich = np.diff(mat.indptr)
    check(np.array_equal(depth, data.transcript_counts.to_numpy()), sid)
    use = (depth >= 10) & (rich >= 5)
    check(use.sum() == retained, sid)
    xy = data[["x_centroid", "y_centroid"]].to_numpy(dtype="f8")
    with np.load(base / "map.npz", allow_pickle=False) as mapped:
        check(
            np.array_equal(mapped["xy"], xy[use])
            and np.array_equal(depth[use], mapped["depth"])
            and np.array_equal(rich[use], mapped["richness"]),
            sid,
        )
    fingerprint = hashlib.sha256()
    for obj in (xy, mat.indptr, mat.indices, mat.data):
        fingerprint.update(obj.tobytes())
    return ex, dict(
        section=sid,
        matrix_key=bundle["cell_feature_matrix.h5"]["file_id"],
        positions_key=bundle["cells.parquet"]["file_id"],
        experiment_key=bundle["experiment.xenium"]["file_id"],
        experiment_sha256=digest(raw["experiment.xenium"]),
        panel_sha256=digest(raw["gene_panel.json"]),
        cell_data_sha256=fingerprint.hexdigest(),
        source=CATALOG,
    )


def key(x):
    return (x["experiment_uuid"], x["slide_id"], x["cassette_uuid"])


def classify(raw):
    codes = defaultdict(dict)

    def code(prefix, value):
        d = codes[prefix]
        return d.setdefault(value, prefix + str(len(d) + 1).zfill(2))

    for field in ("roi_uuid", "analysis_uuid"):
        check(len({x[field] for x in raw.values()}) == 130, field)
    names = defaultdict(list)
    slides = defaultdict(set)
    wells = defaultdict(set)
    cassettes = defaultdict(set)
    for sid, v in raw.items():
        names[v["region_name"]].append(sid)
        slides[v["slide_id"]].add(v["experiment_uuid"])
        wells[key(v)].add(v["well_uuid"])
        cassettes[v["cassette_uuid"]].add(key(v))
    check(Counter(map(len, slides.values())) == {1: 16, 2: 2}, "Check reused slide IDs")
    check(
        len(wells) == len(cassettes) == 20
        and all(len(g) == 1 for g in [*wells.values(), *cassettes.values()]),
        "Cassette scope",
    )
    check(Counter(map(len, names.values())) == {1: 102, 2: 14}, "Region labels")
    result = {}
    for sid, v in raw.items():
        match = [i for i in names[v["region_name"]] if i != sid]
        cls = "unique"
        if match:
            other = raw[match[0]]
            check(
                other["experiment_uuid"] != v["experiment_uuid"]
                or other["slide_id"] != v["slide_id"],
                sid,
            )
            cls = (
                "same_slide_label"
                if other["slide_id"] == v["slide_id"]
                else "different_slide_label"
            )
        result[sid] = dict(
            experiment=code("E", v["experiment_uuid"]),
            slide_label=code("S", v["slide_id"]),
            slide_group=code("A", key(v)),
            region_label=code("R", v["region_name"]),
            repeated_label=cls,
            other_region=match[0] if match else "",
            reused_slide_label=len(slides[v["slide_id"]]) > 1,
            input_cells=v["num_cells"],
            preparation=v["preservation_method"],
        )
    check(
        len(codes["E"]) == 11
        and Counter(x["repeated_label"] for x in result.values())
        == {"same_slide_label": 22, "different_slide_label": 6, "unique": 102},
        "Repeated-label classes",
    )
    return result


def generate():
    archive()
    reference = json.loads(REF.read_text())
    raw = {}
    hashes = []
    for i, (sid, bundle, n) in enumerate(files(), 1):
        ex, proof = validate(sid, bundle, n, reference[sid])
        raw[sid] = ex
        hashes.append(proof)
        if i % 40 == 0:
            print("Checked", i, "regions", flush=True)
    check(
        len({v["cell_data_sha256"] for v in hashes}) == 130,
        "Duplicated cell matrix and coordinates",
    )
    transformed = classify(raw)
    grouped = defaultdict(dict)
    for sid, v in transformed.items():
        r = reference[sid]
        grouped[r["panel"]][sid] = dict(v, retained_cells=r["n"])
    check(set(grouped) == {"BIAD-014", "BIAD-079", "BIAD-094"}, "Archived gene panels")
    payload = {}
    rows = []
    for panel, group in sorted(grouped.items()):
        for k in ("panel_name", "panel_design_id"):
            check(len({raw[sid][k] for sid in group}) == 1, k)
        origin = raw[next(iter(group))]
        for v in group.values():
            if v["other_region"]:
                check(v["other_region"] in group, "Cross-panel name match")
        payload[panel] = dict(
            panel_name=origin["panel_name"],
            source=CATALOG,
            section_data=LINK,
            genes=json.loads((S / panel / "meta.json").read_text())["genes"],
            records=group,
        )
        rows.extend(dict(section=i, panel=panel, **x) for i, x in group.items())
        print(
            panel,
            len(group),
            "regions",
            len({v["slide_group"] for v in group.values()}),
            "slide groups",
            len({v["experiment"] for v in group.values()}),
            "experiments",
        )
    write("regions.tsv", rows)
    write("sources.tsv", hashes)
    (D / "regions.json").write_text(
        json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n"
    )
    print(
        "PASS",
        len(rows),
        "regions",
        sum(r["input_cells"] for r in rows),
        "input cells",
        sum(r["retained_cells"] for r in rows),
        "retained records",
    )


if __name__ == "__main__":
    generate()
