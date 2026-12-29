"""Check label and coordinate alignment in HiMOHub's 260 project maps, never altering atlas files.
Run with python3 -B annotations/annotation/audit_annotation.py
"""

from pathlib import Path
import sys, csv, json
from collections import Counter
import numpy as np
from scipy.spatial import cKDTree

out = Path(__file__).resolve().parent
root = out.parents[1]
sys.path.insert(0, str(root / "study_models"))
import sc_service30 as sc

base = sc.base


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, records):
    with (out / (name + ".tsv")).open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=records[0].keys(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)


lin = {
    r["id"]: r["label"]
    for r in rows(root / "program_catalog/core/data/map_key.tsv")
    if r["map"] == "all"
}
sub = {r["cluster"]: r for r in rows(root / "cellular_landscape/portal/derived/clusters.tsv")}
cats = json.loads((base.H / "categories.json").read_text())
filtered = np.load(root / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
assert len(filtered) == 23031807
units = rows(base.H / "units.tsv")
coverage = np.zeros(len(filtered), dtype=np.uint8)
projects = []
clusters = []
crosses = []
groups = []
samples = []
all_sub = Counter()
full_display_profiles = 0
focus = 153
focus_neighbor = {}
for i, stats in enumerate(sc.AUDIT):
    assert stats["id"] == i
    info = base.info(i)
    n = stats["profiles"]
    project = stats["project"]
    folder = base.path(i)
    fields = info["fields"]
    keys = ("lineage", "subtype", "local")
    with np.load(folder / "cell.npz") as original:
        id_rows = original["row"]
        for unit, offset, size in base._UNITS[i]:
            a, b = int(units[unit]["a"]), int(units[unit]["b"])
            assert units[unit]["project"] == project and size == b - a
            assert np.array_equal(id_rows[offset : offset + size], filtered[a:b])
            coverage[a:b] += 1
        cls0 = original["lineage"]
        sub0 = original["cluster"]
        assert len(id_rows) == n and cls0.min() >= 0 and sub0.min() >= 0
    with np.load(folder / "layout.npz") as data:
        vectors = {k: data[k] for k in keys}
        x, y = data["x"], data["y"]
    assert len(x) == len(y) == n and np.isfinite(x).all() and np.isfinite(y).all()
    anchors = np.load(folder / "anchors.npy")
    assert (
        len(anchors) == min(20000, n) == stats["landmarks"]
        and len(np.unique(anchors)) == len(anchors)
        and 0 <= anchors.min() <= anchors.max() < n
    )
    line_names = [r["label"] for r in fields["lineage"]]
    sub_keys = [r["key"] for r in fields["subtype"]]
    local_names = [r["label"] for r in fields["local"]]
    bklin = np.array(
        [cats["lineage"].index(next(l for l, v in lin.items() if v == key)) for key in line_names]
    )
    bksub = np.array([cats["cluster"].index(key) for key in sub_keys])
    assert np.array_equal(bklin[vectors["lineage"]], cls0)
    assert np.array_equal(bksub[vectors["subtype"]], sub0)
    parent = np.array([line_names.index(lin[sub[key]["lineage"]]) for key in sub_keys])
    assert np.array_equal(parent[vectors["subtype"]], vectors["lineage"])
    all_sub.update({k: r["n"] for k, r in zip(sub_keys, fields["subtype"])})
    preview = None
    for key in keys:
        v = vectors[key]
        assert len(v) == n and v.min() >= 0 and v.max() < len(fields[key]) == stats[key + "_groups"]
        assert np.array_equal(np.bincount(v), [r["n"] for r in fields[key]])
        ix, px, py, pk = base.preview(i, key)
        if preview is not None:
            assert np.array_equal(ix, preview)
        preview = ix
        assert np.array_equal(px, x[ix]) and np.array_equal(py, y[ix]) and np.array_equal(pk, v[ix])
    full_display_profiles += len(preview)
    labels = vectors["local"]
    size = len(local_names)
    crosstab = {}
    d = dict(id=i, project=project)
    stats_proj = dict(
        **d,
        profiles=n,
        cell=stats["cells"],
        nucleus=stats["nuclei"],
        anchors=len(anchors),
        displayed=len(preview),
        samples=stats["samples"],
        donors=stats["donor_codes"],
        linked=stats["linked"],
        local=size,
    )
    for key in keys[:2]:
        num = len(fields[key])
        counts = np.bincount(labels * num + vectors[key], minlength=size * num).reshape(size, num)
        crosstab[key] = counts
        gt = (counts > 0).sum(1)
        purity = counts.max(1) / counts.sum(1)
        stats_proj.update(
            {
                key: num,
                key + "_local_multi": int(np.count_nonzero(gt > 1)),
                key + "_local_lt50": int((purity < 0.5).sum()),
                key + "_local_lt80": int((purity < 0.8).sum()),
                key + "_dominant_profiles": int(counts.max(1).sum()),
                key + "_dominant_fraction": round(counts.max(1).sum() / n, 6),
                key + "_split_across_local": int(((counts > 0).sum(0) > 1).sum()),
            }
        )
        for j, label in enumerate(fields[key]):
            vals = counts[:, j]
            groups.append(
                dict(
                    **d,
                    annotation=key,
                    key=label.get("key", label["label"]),
                    label=label["label"],
                    n=int(vals.sum()),
                    local_clusters=int((vals > 0).sum()),
                    local_ge10pct=int((vals >= 0.1 * vals.sum()).sum()),
                    top_local=local_names[vals.argmax()],
                    top_local_n=int(vals.max()),
                    top_local_fraction=round(vals.max() / vals.sum(), 6),
                )
            )
    projects.append(stats_proj)
    for j, k in enumerate(local_names):
        a, b = crosstab["lineage"][j], crosstab["subtype"][j]
        total = int(a.sum())
        assert k == "L" + str(j + 1) + " · " + line_names[a.argmax()]
        clusters.append(
            dict(
                **d,
                local=k,
                n=total,
                lineage_ct=int((a > 0).sum()),
                lineage_top=line_names[a.argmax()],
                lineage_n=int(a.max()),
                lineage_fraction=round(a.max() / total, 6),
                lineage_ct_ge10pct=int((a >= 0.1 * total).sum()),
                subtype_ct=int((b > 0).sum()),
                subtype_top=sub_keys[b.argmax()],
                subtype_n=int(b.max()),
                subtype_fraction=round(b.max() / total, 6),
                subtype_ct_ge10pct=int((b >= 0.1 * total).sum()),
                median_x=round(float(np.median(x[labels == j])), 4),
                median_y=round(float(np.median(y[labels == j])), 4),
            )
        )
        for k2 in np.flatnonzero(b):
            crosses.append(
                dict(
                    **d,
                    local=k,
                    lineage=line_names[parent[k2]],
                    subtype=sub_keys[k2],
                    n=int(b[k2]),
                    fraction_of_local=round(b[k2] / total, 6),
                )
            )
    if i == focus:
        sample = np.load(sc.W / "clinical_final" / f"{i}.npz")["sample"]
        assert np.count_nonzero(sample) == n and stats["linked"] == 0
        pos = np.column_stack([x, y])
        assert len(pos) == 6798
        distances, neighbors = cKDTree(pos).query(pos, k=11)
        focus_neighbor.update(
            unique_xy=int(len(np.unique(pos, axis=0))),
            nearest_neighbor_zero=int((distances[:, 1] == 0).sum()),
        )
        for key, arr in {**vectors, "sample": sample}.items():
            fraction = np.mean(arr[neighbors[:, 1:]] == arr[:, None])
            freq = np.bincount(arr).astype(float)
            expected = (freq @ (freq - 1)) / (n * (n - 1))
            focus_neighbor[key] = dict(
                same_label_fraction=round(fraction, 5), permutation_expectation=round(expected, 5)
            )
        for j, k in enumerate(local_names):
            vals = np.bincount(sample[labels == j].astype(int), minlength=5)
            samples.append(
                dict(
                    local=k,
                    n=int(vals.sum()),
                    **{f"sample{u}": int(v) for u, v in enumerate(vals[1:], 1)},
                    largest_sample_fraction=round(vals.max() / vals.sum(), 5),
                )
            )
        print(stats_proj, focus_neighbor, flush=True)
assert np.all(coverage == 1)
assert len(all_sub) == 258 and all(int(sub[k]["n"]) == v for k, v in all_sub.items())
assert (
    len(projects) == 260
    and sum(d["cell"] for d in projects) == 18770949
    and sum(d["nucleus"] for d in projects) == 4260858
)
summary = {
    "projects": len(projects),
    "profiles": len(filtered),
    "lineages": len(lin),
    "numbered_subtypes": len(all_sub),
    "local_clusters": len(clusters),
    "anchors": sum(d["anchors"] for d in projects),
    "direct_fits": sum(d["anchors"] == d["profiles"] for d in projects),
    "full_displays": sum(d["displayed"] == d["profiles"] for d in projects),
    "displayed": full_display_profiles,
    "zero_donor_projects": sum(d["donors"] == 0 for d in projects),
    "focus": projects[focus],
    "focus_xy10NN": focus_neighbor,
}
for key in keys[:2]:
    aggregate = {}
    for items, name in [
        (clusters, "local"),
        ([a for a in clusters if a["id"] == focus], "focus_local"),
    ]:
        pct = np.array([v[key + "_n"] / v["n"] for v in items])
        count = sum(v[key + "_n"] for v in items)
        total = sum(v["n"] for v in items)
        aggregate[name] = dict(
            n=len(items),
            mixed=int((pct < 1).sum()),
            lt50=int((pct < 0.50).sum()),
            lt80=int((pct < 0.8).sum()),
            ge90=int((pct >= 0.90).sum()),
            median=float(np.median(pct)),
            weighted=count / total,
            dominant_profiles=count,
            ge2_labels_at_least_10pct=sum(v[key + "_ct_ge10pct"] >= 2 for v in items),
        )
    gg = [d for d in groups if d["annotation"] == key]
    aggregate.update(
        proj_labels=len(gg),
        spread_across_clusters=sum(g["local_clusters"] > 1 for g in gg),
        spread_ge2_at_least_10pct=sum(g["local_ge10pct"] >= 2 for g in gg),
        projects_with_mixed=sum(d[key + "_local_multi"] > 0 for d in projects),
    )
    summary[key] = aggregate
for name, items in [
    ("project_summary", projects),
    ("cluster_summary", clusters),
    ("label_summary", groups),
    ("local_by_atlas", crosses),
    ("GSE266897_by_sample", samples),
    ("GSE266897_clusters", [a for a in clusters if a["id"] == focus]),
    ("GSE266897_labels", [a for a in groups if a["id"] == focus]),
]:
    write(name, items)
(out / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
print(json.dumps(summary, indent=2, ensure_ascii=False))
