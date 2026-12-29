"""Aggregate supplementary public study labels. No changes to atlas calls or original source tables."""

from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv, gzip, hashlib, h5py, json, numpy as np, re, sys

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
S8 = ROOT / "reference_atlas"
sys.path.insert(0, str(ROOT / "study_models"))
from sc_service30 import AUDIT, base


def read(fn):
    with fn.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    path = OUT / (name + ".tsv")
    temp = path.with_suffix(".temp")
    with temp.open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    temp.replace(path)


units = read(S8 / "release/units.tsv")
master = {(int(r["id"]), r["code"]): r for r in read(OUT.parent / "clusters.tsv")}
manifest = {r["file_id"]: r for r in read(ROOT / "source_registry/tables/manifest.tsv")}
atlas = np.load(S8 / "release/analysis_rows.npy", mmap_mode="r")
line_names = {
    r["id"]: r["label"]
    for r in read(ROOT / "program_catalog/core/data/map_key.tsv")
    if r["map"] == "all"
}


def category(h, name):
    a = h[name]
    codes = a["codes"][:]
    assert codes.min() >= -1
    return np.append(a["categories"].asstr()[:], [""])[codes]


def tenx(file):
    with h5py.File(file, "r") as z:
        return z["matrix/barcodes"].asstr()[:]


def file_for(project, suffix):
    result = [
        r for r in manifest.values() if r["projects"] == project and r["name"].endswith(suffix)
    ]
    assert len(result) == 1
    return result[0]


def prefetch(inputs):
    with ProcessPoolExecutor(max_workers=4) as pool:
        return list(pool.map(tenx, inputs))


def get_data(i):
    p = AUDIT[i]["project"]
    unitlist = [u for u in units if u["project"] == p]
    assert unitlist
    x = {}
    if i in {239, 244}:
        src = file_for(p, "_cell_metadata.tsv.gz" if i == 239 else "_scRNA_metadata.csv.gz")
        field = "cluster" if i == 239 else "cell.names"
        with gzip.open(src["path"], "rt") as f:
            for record in csv.DictReader(f, delimiter="\t" if i == 239 else ","):
                if i == 239:
                    key = record["cell"]
                else:
                    key = record["mtx_colnames"].replace(".", "-", 1)
                    assert (
                        key.startswith(record["cellID"] + "_")
                        and record["new_colnames"] == record["cellID"] + "_" + record["sample_ID"]
                    )
                digest = hashlib.sha256((p + "|" + key).encode()).hexdigest()[:20]
                assert digest not in x
                x[digest] = record[field]
        assert len(unitlist) == 1
        return x, {}, src["name"] + " " + field
    src = file_for(p, ".h5ad")
    field = {61: "celltype", 62: "celltype_l1", 226: "cell_type_lvl2"}[i]
    with h5py.File(src["path"], "r") as f:
        h = f["obs"]
        keys = h["_index"].asstr()[:]
        samples = category(h, "sample" if i != 226 else "sample_name")
        labels = category(h, field)
        high = category(h, "cell_type_lvl1") if i == 226 else [""] * len(samples)
        for s, k, label, lv1 in zip(samples, keys, labels, high):
            assert s
            if i == 61:
                assert k.startswith(s + "__")
                bc = k.split("__")[1]
            elif i == 62:
                bc = re.fullmatch(r"([ACGT]{16}-1)(?:-[12])?", k)[1]
            else:
                bc = re.fullmatch(r"([ACGT]{24}-1)-Bexp[0-9]+[abc]?-[0-9]+", k)[1]
                if lv1 == "Epithelium" and label:
                    label = "Epithelium / " + label
            assert (s, bc) not in x
            x[s, bc] = label
    inputs = [manifest[u["file_id"]] for u in unitlist]
    bcs = prefetch([entry["path"] for entry in inputs])
    index = {}
    if i == 62:
        # Unique, exact full barcode-set containment in one and only one source unit.
        barsets = [set(u) for u in bcs]
        for s in set(samples):
            ref = {k for t, k in x if t == s}
            assert len(ref) > 100 and all(len(v) == len(b) for v, b in zip(barsets, bcs))
            candidates = [j for j, v in enumerate(barsets) if ref.issubset(v)]
            assert len(candidates) == 1
            j = candidates[0]
            assert unitlist[j]["unit"] not in index
            index[unitlist[j]["unit"]] = (s, bcs[j])
        assert len(index) == len(unitlist)
        return x, index, src["name"] + " obs." + field
    seen = set()
    for u, entry, bc in zip(unitlist, inputs, bcs):
        nm = entry["name"]
        m = re.search("CM_?([0-9]+)" if i == 61 else "_P([0-9]+)_", nm)
        s = ("CM" if i == 61 else "ST_") + m[1]
        assert s not in seen and len(set(bc)) == len(bc)
        seen.add(s)
        index[u["unit"]] = (s, bc)
        ref = {k for t, k in x if t == s}
        overlap = [len(ref.intersection(v)) for v in bcs]
        assert ref and ref.issubset(set(bc)) and overlap.count(len(ref)) == 1
    assert seen == set(samples)
    return (
        x,
        index,
        src["name"] + " " + ("obs.cell_type_lvl1 + obs." if i == 226 else "obs.") + field,
    )


def broad(i, label):
    if i == 239:
        return {
            "Monocytes": "MonoMac",
            "Erythrocytes": "Erythroid",
            "Hepatocytes": "Hepatocyte",
            "Fibroblasts": "Fibroblast",
        }.get(label, "")
    if i == 244:
        if "T-cells" in label or label in {"MAITs", "Tregs"}:
            return "T"
        return ""
    if i == 61:
        return {
            "B cells": "B",
            "Cardiomyocytes": "Cardiomyocyte",
            "Classical Mono": "MonoMac",
            "Nonclassical Mono": "MonoMac",
            "Macrophages": "MonoMac",
            "Endothelium": "Endothelial",
            "Fibroblasts": "Fibroblast",
            "Pericytes": "Mural",
            "SmoothMuscle": "Mural",
            "T cells": "T",
        }.get(label, "")
    if i == 62:
        return {
            "T": "T",
            "B": "B",
            "FIB": "Fibroblast",
            "MAC": "MonoMac",
            "Mono": "MonoMac",
            "MAST": "Mast",
            "cDC": "DC",
            "pDC": "DC",
        }.get(label, "")
    if i == 226:
        if label.startswith("Epithelium / "):
            return "Epithelial"
        return {
            "B_cells": "B",
            "DC": "DC",
            "Endothelial_cells": "Endothelial",
            "Fibroblasts": "Fibroblast",
            "Mast": "Mast",
            "Plasma": "Plasma",
        }.get(label, "")
    return ""


def top(counts):
    if not counts:
        return "", 0, 0
    n = max(counts.values())
    best = sorted(label for label, c in counts.items() if c == n)
    return (best[0] if len(best) == 1 else ""), n, int(len(best) > 1)


def aggregate(i, lookup=get_data, classify=broad):
    p = AUDIT[i]["project"]
    info = base.info(i)
    path = base.path(i)
    with np.load(path / "cell.npz", allow_pickle=False) as cells:
        rows = cells["row"]
    with np.load(path / "layout.npz", allow_pickle=False) as lay:
        local = lay["local"]
    assert (
        len(rows) == len(local)
        and np.all(rows[1:] > rows[:-1])
        and np.array_equal(atlas[np.searchsorted(atlas, rows)], rows)
    )
    data, indices, source = lookup(i)
    hits = Counter()
    seen = set()
    ok = 0
    with h5py.File(S8 / "release/HiMOHub.h5ad", "r") as f:
        obs = f["obs"]
        for u in units:
            if u["project"] != p:
                continue
            a, b = np.searchsorted(rows, [int(u["start"]), int(u["stop"])])
            if a == b:
                continue
            with gzip.open((S8 / u["matrix"]).parent / "obs.tsv.gz", "rt") as inp:
                lut = list(csv.DictReader(inp, delimiter="\t"))
            start, end = int(rows[a]), int(rows[b - 1]) + 1
            cut = rows[a:b] - start
            offsets = obs["source_index"][start:end][cut]
            raw = obs["row"][start:end][cut]
            assert all(0 <= w < len(lut) and int(lut[w]["row"]) == r for w, r in zip(offsets, raw))
            for j, w, r in zip(local[a:b], offsets, raw):
                if i in {239, 244}:
                    key = lut[w]["barcode"]
                    assert key in data
                else:
                    s, bc = indices[u["unit"]]
                    key = (s, bc[r])
                assert key not in seen
                seen.add(key)
                if key in data:
                    ok += 1
                hits[int(j), data.get(key, "")] += 1
    assert len(seen) == len(rows)
    print(i, p, "rows", len(rows), "exact", ok, source, flush=True)
    clusters = []
    detail = []
    cc = []
    for j, row in enumerate(info["fields"]["local"]):
        code = row["label"].split(" · ")[0]
        ref = master[i, code]
        n = int(ref["n"])
        assert ref["project"] == p and int(ref["linked"]) == 0
        lab = Counter()
        lines = Counter()
        unknown = all_n = 0
        for (k, raw), count in sorted(hits.items()):
            if j != k:
                continue
            all_n += count
            typed = raw.casefold() not in {"", "unassigned", "unknown"}
            lin = line_names.get(classify(i, raw), "")
            if typed:
                lab[raw] += count
            elif raw:
                unknown += count
            if lin:
                lines[lin] += count
            detail.append(
                dict(
                    id=i,
                    project=p,
                    code=code,
                    label=raw,
                    n=count,
                    usable=int(typed),
                    lineage=lin,
                    used=0,
                    previous_conflict=0,
                    source=source if raw else "",
                )
            )
        assert all_n == n
        first, freq, tie = top(lab)
        leader, total, lin_tie = top(lines)
        linked = sum(lab.values())
        mapped = sum(lines.values())
        clusters.append(
            dict(
                id=i,
                code=code,
                n=n,
                linked=linked,
                top_label=first,
                top_n=freq,
                lineage=leader,
                lineage_n=total,
                source=source if linked else "",
                mapped=mapped,
                used=0,
                unknown=unknown,
                flagged_label_n=0,
                label_tie=tie,
                lineage_tie=lin_tie,
                project=p,
            )
        )
        for cat, v in lines.most_common():
            cc.append(dict(id=i, code=code, project=p, lineage=cat, n=v))
    return clusters, detail, cc


if __name__ == "__main__":
    parts = [aggregate(i) for i in (239, 244, 61, 226, 62)]
    for name, part in zip(["clusters", "label_counts", "lineage_counts"], zip(*parts)):
        rows = [r for block in part for r in block]
        assert list(rows[0]) == list(read(OUT.parent / (name + ".tsv"))[0])
        write(name, rows)
