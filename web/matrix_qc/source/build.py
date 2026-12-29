"""Cross-tabulate deposited cell annotations in local clusters of the named reference atlas population."""

from pathlib import Path
import csv, json, re, sys
from collections import Counter
import numpy as np
import h5py

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
REL = ROOT / "reference_atlas/release"
S58 = ROOT / "annotations/annotation"
sys.path[0:0] = [str(ROOT / "study_models"), str(ROOT / "reference_atlas/names")]
from sc_service30 import AUDIT, base
from ontology import major


def tsv(fn):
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


line_names = {
    r["id"]: r["label"]
    for r in tsv(ROOT / "program_catalog/core/data/map_key.tsv")
    if r["map"] == "all"
}
assert len(line_names) == 33
conflicts = {(r["project"], r["label"]) for r in tsv(ROOT / "reference_atlas/names/conflicts.tsv")}


def usable(label):
    return label.strip().casefold() not in {
        "",
        "unknown",
        "nan",
        "none",
        "na",
        "n/a",
        "unassigned",
        "unclassified",
        "not reported",
        "undefined",
    }


def broad(label):
    # Never use expression-derived corrections as an independent source label.
    if label in {"B_Plasma", "B_Plasma_LowInfo", "HSCs", "NKTcell"}:
        return ""
    if label in {"Smooth-Muscle", "Smooth-Muscle_MT-tRNAs"}:
        return line_names["Mural"]
    return line_names.get(major(label), "") if usable(label) else ""


def top(counts):
    if not counts:
        return "", 0, 0
    n = max(counts.values())
    best = sorted(label for label, c in counts.items() if c == n)
    return (best[0] if len(best) == 1 else ""), n, len(best)


idx = np.load(REL / "analysis_rows.npy", mmap_mode="r")
assert len(idx) == 23031807 and np.all(idx[1:] > idx[:-1])
with h5py.File(REL / "HiMOHub.h5ad", "r") as f:
    z = f["obs"]
    # Each vector is subset immediately using the approved selection. Only the named set is retained.
    labels = z["label/categories"].asstr()[:]
    codes = z["label/codes"][:][idx]
    used = z["source_label_used"][:][idx].astype(bool)
    project = z["project/codes"][:][idx]
    names = z["project/categories"].asstr()[:]
assert codes.min() >= 0 and codes.max() < len(labels)
cl58 = {(int(r["id"]), r["local"]): r for r in tsv(S58 / "cluster_summary.tsv")}
assert len(cl58) == 5210
clusters = []
detail = []
projects = []
cc = []
seen = np.zeros(len(idx), "u1")
unitrows = tsv(base.H / "units.tsv")
for i, audit in enumerate(AUDIT):
    p = audit["project"]
    assert audit["id"] == i and names[i] == p
    info = base.info(i)
    path = base.path(i)
    with np.load(path / "cell.npz", allow_pickle=False) as cells:
        r = cells["row"]
    with np.load(path / "layout.npz", allow_pickle=False) as lay:
        local = lay["local"]
    pos = np.searchsorted(idx, r)
    assert np.array_equal(idx[pos], r) and np.all(project[pos] == i)
    assert np.all(pos[1:] > pos[:-1])
    assert len(r) == len(local) == audit["profiles"]
    for uid, offset, size in base._UNITS[i]:
        u = unitrows[uid]
        a, b = int(u["a"]), int(u["b"])
        assert (
            u["project"] == p
            and size == b - a
            and np.array_equal(r[offset : offset + size], idx[a:b])
        )
    seen[pos] += 1
    lc = info["fields"]["local"]
    assert local.min() >= 0 and local.max() == len(lc) - 1
    codes_i = codes[pos]
    used_i = used[pos]
    keys = local.astype("int64") * len(labels) + codes_i

    def matrix(sel):
        return np.bincount(keys[sel], minlength=len(lc) * len(labels)).reshape(len(lc), -1)

    dist = matrix(slice(None))
    used_dist = matrix(used_i)
    assert np.all(used_dist <= dist)
    study = []
    for j, row in enumerate(lc):
        label = row["label"]
        code = label.split(" · ")[0]
        assert re.fullmatch("L[0-9]+", code)
        n = row["n"]
        assert dist[j].sum() == n == int(cl58[(i, label)]["n"])
        lab = Counter()
        lines = Counter()
        unknown = conflicted = 0
        for k in np.flatnonzero(dist[j]):
            raw = labels[k]
            count = int(dist[j, k])
            was_used = int(used_dist[j, k])
            typed = usable(raw)
            is_conflict = (p, raw) in conflicts
            lin = broad(raw)
            if typed:
                lab[raw] += count
            elif raw:
                unknown += count
            if lin:
                lines[lin] += count
            if is_conflict:
                conflicted += count
            detail.append(
                dict(
                    id=i,
                    project=p,
                    code=code,
                    label=raw,
                    n=count,
                    usable=int(typed),
                    lineage=lin,
                    used=was_used,
                    previous_conflict=int(is_conflict),
                    source="reference atlas obs.label" if raw else "",
                )
            )
        first, freq, tie = top(lab)
        leader, total, lin_tie = top(lines)
        linked = sum(lab.values())
        mapped = sum(lines.values())
        prior = int(used_dist[j].sum())
        item = dict(
            id=i,
            code=code,
            n=n,
            linked=linked,
            top_label=first,
            top_n=freq,
            lineage=leader,
            lineage_n=total,
            source="reference atlas obs.label" if linked else "",
            mapped=mapped,
            used=prior,
            unknown=unknown,
            flagged_label_n=conflicted,
            label_tie=int(tie > 1),
            lineage_tie=int(lin_tie > 1),
            project=p,
        )
        assert n >= linked >= mapped >= total
        assert n >= linked >= freq
        clusters.append(item)
        study.append(item)
        for cat, v in lines.most_common():
            cc.append(dict(id=i, code=code, project=p, lineage=cat, n=v))
    projects.append(
        dict(
            id=i,
            project=p,
            clusters=len(study),
            clusters_labeled=sum(bool(r["linked"]) for r in study),
            clusters_mapped=sum(bool(r["lineage"]) for r in study),
            **{
                f: sum(r[f] for r in study)
                for f in ("n", "linked", "mapped", "used", "unknown", "flagged_label_n")
            },
        )
    )
assert seen.min() == seen.max() == 1 and len(clusters) == 5210
assert sum(t["n"] for t in detail) == sum(t["n"] for t in clusters) == len(idx)
assert len({(t["id"], t["code"]) for t in clusters}) == len(clusters)
write("clusters", clusters)
write("label_counts", detail)
write("lineage_counts", cc)
write("projects", projects)
stats = dict(projects=len(projects), clusters=len(clusters))
for key in ["n", "linked", "mapped", "used", "unknown", "flagged_label_n"]:
    stats[key] = sum(r[key] for r in projects)
    stats[key + "_projects"] = sum(bool(r[key]) for r in projects)
    stats[key + "_clusters"] = sum(bool(r[key]) for r in clusters)
stats["lineage_ties"] = sum(r["lineage_tie"] for r in clusters)
stats["label_ties"] = sum(r["label_tie"] for r in clusters)
stats["distinct_source_labels"] = len({r["label"] for r in detail if r["usable"]})
(OUT / "summary.json").write_text(json.dumps(stats, ensure_ascii=False, indent=2) + "\n")
print(json.dumps(stats, indent=2))
