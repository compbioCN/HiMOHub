from pathlib import Path
import numpy as np, json, csv
from collections import Counter, defaultdict

R = Path(__file__).resolve().parent
files = ["bulk", "meth", "genetics", "legacy", "extra"] + (
    ["profiles"] if (R / "profiles.json").exists() else []
)
allrows = [dict(r, source=k) for k in files for r in json.loads((R / (k + ".json")).read_text())]
keys = {r["key"]: r for r in allrows}
assert len(keys) == len(allrows)


def file(key):
    if key not in keys:
        raise KeyError(key)
    return R / "cache" / (key + ".npz")


def value(v):
    if isinstance(v, bytes):
        return v.decode("utf-8", errors="replace")
    if isinstance(v, np.str_):
        return str(v)
    if not np.isfinite(v):
        return None
    return v.item()


def volcano_preview(a, order, d):
    """Keep all-model BH q values even when searching. Count before sampling."""
    cutoff = float(d.get("cutoff", 0.05))
    if not 0 < cutoff <= 1:
        raise ValueError("Invalid volcano cutoff")
    p = a["p"].astype(float, copy=False)
    q = a["q_recomputed" if "q_recomputed" in a else "q"].astype(float, copy=False)

    def count(v):
        values = v[order]
        return int(np.count_nonzero((values >= 0) & (values < cutoff)))

    stats = dict(cutoff=cutoff, p=count(p), q=count(q))
    m = len(order)
    if not m or d.get("view") == "volcano-counts":
        return stats, []
    # Include the most extreme raw P values as well as the existing q-ranked sample.
    best = min(220, m)
    rank = np.argpartition(p[order], best - 1)[:best]
    ids = np.unique(
        np.r_[order[:best], order[rank], order[np.linspace(0, m - 1, min(m, 2200), dtype=int)]]
    )
    x = a["effect"][ids]
    y = -np.log10(np.maximum(p[ids], 1e-300))
    labels = a[a.files[0]][ids]
    fallback = a["feature"][ids] if "feature" in a else labels
    data = [
        [
            float(x[j]),
            float(y[j]),
            value(labels[j]) or value(fallback[j]),
            int(q[i] < 0.05),
            float(p[i]),
            value(q[i]),
        ]
        for j, i in enumerate(ids)
        if np.isfinite(x[j]) and 0 <= p[i] <= 1
    ]
    return stats, data


def query(d):
    if d.get("view") == "index":
        return index
    k = d["key"]
    desc = keys[k]
    n = desc["rows"]
    q = d.get("q", "").strip().lower()
    start = max(int(d.get("offset", 0)), 0)
    if len(q) > 80:
        raise ValueError("Search up to 80 characters")
    with np.load(file(k), allow_pickle=False) as a:
        if q:
            choose = np.zeros(n, bool)
            for s in a.files:
                if s not in (
                    "name",
                    "gene",
                    "feature",
                    "probe",
                    "rs",
                    "term",
                    "cell_label",
                    "uniprot",
                    "variant",
                    "chr",
                    "ensembl",
                    "marker",
                    "gwas_lead",
                    "qtl_lead",
                    "marker",
                    "lineage",
                    "term",
                ):
                    continue
                u = a[s]
                if u.dtype.kind == "S":
                    choose |= np.char.find(np.char.lower(u), q.encode()) >= 0
                else:
                    choose |= np.char.find(u.astype(str), q) >= 0
            order = np.flatnonzero(choose)
        else:
            order = np.arange(n)
        volcano = "effect" in desc["fields"] and not desc.get("descriptive")
        if d.get("view") == "volcano-counts":
            if not volcano:
                raise ValueError("Select a volcano plot")
            return volcano_preview(a, order, d)[0]
        ix = order[start : start + 50]
        cols = {s: [value(v) for v in a[s][ix]] for s in a.files}
        rows = [dict(zip(cols, vals)) for vals in zip(*cols.values())]
        m = len(order)
        scatter = []
        if volcano and not start and d.get("stats") == "1":
            stats, scatter = volcano_preview(a, order, d)
            return dict(data=desc, count=m, rows=rows, preview=scatter, stats=stats)
        if m and not start and not desc.get("descriptive"):
            ids = np.unique(
                np.r_[order[: min(220, m)], order[np.linspace(0, m - 1, min(m, 2200), dtype=int)]]
            )
            y = desc["sort"] if desc["sort"] in ("p_min", "h4") else "p"
            xs = a["effect"][ids] if "effect" in a else 1 + np.searchsorted(order, ids)
            ys = a[y][ids].astype(float)
            if y != "h4":
                ys = -np.log10(np.maximum(ys, 1e-300))
            valid = np.isfinite(ys) & np.isfinite(xs)
            zz = a[a.files[0]][ids]
            sig = (
                a["q"][ids] < 0.05
                if "q" in a
                else (
                    ys > 0.8
                    if y == "h4"
                    else ys > -np.log10(5e-8)
                    if y == "p_min"
                    else np.zeros(len(ids), bool)
                )
            )
            scatter = [
                [round(float(xx), 6), round(float(yy), 5), value(zz[i]), int(sig[i])]
                for i, (xx, yy) in enumerate(zip(xs, ys))
                if valid[i]
            ]
    return dict(data=desc, count=m, rows=rows, preview=scatter)


def build():
    reg = json.loads((R.parent / "portal/explorer/registry.json").read_text())
    rd = defaultdict(list)
    for r in reg["rows"]:
        rd[r["project"]].append(r)
    names = {
        "array": "Microarray",
        "bulk_RNA": "Bulk RNA",
        "spatial_RNA": "Spatial RNA",
        "spatial_IF": "Spatial protein",
        "DNA_methylation": "DNA methylation",
        "Olink": "Protein panel",
        "SomaScan": "Protein panel",
        "autoantibody": "Protein panel",
        "cytokine_array": "Protein panel",
        "immune_capture": "Protein panel",
        "microbiome_KO": "16S",
        "metabolomics": "Metabolomics",
        "lipidomics": "Lipidomics",
        "saliva_metabolites": "Metabolomics",
        "scATAC": "ATAC",
        "TCR": "TCR / BCR",
        "BCR": "TCR / BCR",
        "flow": "Flow",
        "fecal_metaproteome": "Proteomics",
        "CpG_RNA": "DNA methylation",
    }
    results = defaultdict(list)
    remain = []
    for d in allrows:
        assert file(d["key"]).is_file()
        s = d["assay"]
        a = names.get(
            s, "Proteomics" if s.startswith("MS_") else "ATAC" if s.startswith("ATAC_") else s
        )
        c = rd[d["project"]]
        matched = [i for i in c if i["assay"] == a]
        if len(matched) != 1:
            remain.append((d["project"], a, ",".join(j["assay"] for j in c), d["key"]))
            continue
        results[matched[0]["idx"]].append(d["key"])
    print(
        "remaining", len(remain), Counter((x[1], x[2]) for x in remain).most_common(26), remain[:3]
    )
    status = []
    for r in reg["rows"]:
        n = len(results.get(r["idx"], []))
        status.append(
            dict(
                idx=r["idx"],
                project=r["project"],
                assay=r["assay"],
                tables=n,
                access="project map"
                if r["status"] == "Named atlas"
                else "feature tables"
                if n
                else "registration",
            )
        )
    with (R / "coverage.tsv").open("w") as fp:
        w = csv.DictWriter(fp, status[0], delimiter="\t")
        w.writeheader()
        w.writerows(status)
    print(Counter(t["access"] for t in status), sum(x["tables"] for x in status))
    with (R / "unlinked.tsv").open("w") as fp:
        w = csv.writer(fp, delimiter="\t")
        w.writerow(["project", "assay", "registry_assay", "key"])
        w.writerows(remain)
    (R / "linked.json").write_text(json.dumps(results))


if __name__ == "__main__":
    build()
else:
    index = {"links": json.loads((R / "linked.json").read_text()), "tables": allrows}
