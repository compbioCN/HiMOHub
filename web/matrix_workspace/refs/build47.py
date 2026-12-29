"""Condense measured reference atlas cluster means and the portal's 85 signatures for the browser."""

from pathlib import Path
from collections import defaultdict
import csv, json, sys, re
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "reference_atlas/release"), str(ROOT / "cellular_landscape")]
from open_atlas import summary
from perstudy import service as atlas


def read(p):
    return list(csv.DictReader(p.open(), delimiter="\t"))


def write(name, data):
    (HERE / name).write_text(
        json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    )


def portal_programs():
    folder = ROOT / "cellular_landscape/programs/public"
    names = {
        atlas._ALIAS.get(d["name"], d["name"]): d["theme"]
        for d in read(folder / "Family_summary.tsv")
    }
    genes = defaultdict(dict)
    for d in read(folder / "Consensus_genes.tsv"):
        name = atlas._ALIAS.get(d["family"], d["family"])
        row = genes[name]
        assert len(row) + 1 == int(d["rank"])
        row[d["gene"]] = float(d["weight"])
    assert len(names) == len(genes) == len(atlas._SIGNATURES) == 85
    assert set(atlas._SIGNATURES) == set(
        json.loads((ROOT / "paired_tissues/study/programs/index.json").read_text())
    )
    output = []
    for name, s in atlas._SIGNATURES.items():
        assert s == list(genes[name])
        output.append(
            dict(name=name, theme=names[name], genes=s, weights=list(genes[name].values()))
        )
    return output


folder = ROOT / "backend/index"
labels = json.loads((folder / "labels.json").read_text())
catalog = json.loads((folder / "catalog.json").read_text())
data = np.load(folder / "data.npy", mmap_mode="r")
symbols = atlas._GENES
assert data.shape == (len(symbols), len(labels), 3)
assert len(set(g.upper() for g in symbols)) == len(symbols)
code = {r["label"]: r["key"] for p in atlas._DISPLAY["projects"] for r in p["subtypes"]}
full = {v: k for k, v in code.items()}
with summary() as db:
    rows = db.execute(
        "SELECT cluster,name,n,markers,cell,nucleus FROM analysis_clusters ORDER BY cluster"
    ).fetchall()
    verify = {
        (pr, k): n
        for k, pr, n in db.execute(
            "SELECT cluster,project,SUM(n) FROM analysis_strata GROUP BY cluster,project"
        )
    }
    sources = dict(db.execute("SELECT DISTINCT project,block FROM analysis_strata"))
assert len(rows) == len(code) == len(full) == 258
assert len(sources) == 260 and len(set(sources.values())) == 240
assert sum(r[2] for r in rows) == 23031807
assert sum(r[4] for r in rows) == 18770949
assert sum(r[5] for r in rows) == 4260858
clusters = {k: j for j, (k, *_) in enumerate(rows)}
types = [catalog["subtypes"][full[r[0]]] for r in rows]
assert len(set(types)) == 33
profiles = np.array([r[2] for r in rows])
ind, cols, counts, projects = [], [], [], []
for col, (i, field, s, n) in enumerate(labels):
    if field != "subtype":
        continue
    key = code[s]
    proj = atlas._STUDIES[i]["project"]
    assert verify.pop((proj, key)) == n
    ind.append(clusters[key])
    cols.append(col)
    counts.append(n)
    projects.append(i)
assert len(ind) == 20392 and not verify
ind = np.array(ind)
cols = np.array(cols)
counts = np.array(counts)
projects = np.array(projects)
assert np.array_equal(np.bincount(ind, weights=counts), profiles)
assert np.all([k in full and full[k].split(" · ")[0] == s for k, s, *_ in rows])
group = csr_matrix((np.ones(len(ind)), (ind, cols)), shape=(len(rows), len(labels)))


def agg():
    out = np.zeros((3, len(rows), len(symbols)), np.float64)
    for lo in range(0, len(symbols), 128):
        v = data[lo : lo + 128]
        for ch in range(3):
            out[ch, :, lo : lo + len(v)] = group @ v[:, :, ch].T
    assert (out[1] <= profiles[:, None]).all() and (out[1] >= out[2]).all()
    return out


def means(S, N):
    return np.divide(S, N, where=N > 0, out=np.zeros_like(S, dtype=np.float64))


def markers(S, N):
    mu = means(S, N)
    # Require measurements in every cluster. Exclude broadly technical genes.
    ok = (N >= profiles[:, None] * 0.50).all(axis=0)
    ok &= np.array(
        [
            not re.match(
                r"^(?:MT-|RPL\d|RPS\d|RPSA$|MALAT1$|XIST$|TSIX$|TTTY|RPS4Y|KDM5D$|UTY$|DDX3Y$|EIF1AY$|ZFY$|USP9Y$)",
                g,
            )
            for g in symbols
        ]
    )
    legend = np.array([t for t in sorted(set(types))])
    bytype = np.array([np.array(types) == t for t in legend], float)
    big = means(bytype @ S, bytype @ N)
    selected = set()

    def add(x, base, n):
        strength = (x - base) / np.sqrt(base + 0.01)
        strength[:, ~ok] = -np.inf
        selected.update(np.argsort(-strength, axis=1)[:, :n].ravel().tolist())

    add(big, big.mean(axis=0), 25)
    add(mu, bytype.T @ big, 8)
    for _, _, _, m, *_ in rows:
        for gene in m.split("|"):
            j = atlas._GENEMAP[gene.upper()]
            if ok[j]:
                selected.add(j)
    return np.array(sorted(selected))


def centers(S, N, idx):
    u = means(S[:, idx], N[:, idx])
    assert (N[:, idx] > 0).all()
    # Exact order incl ties, no rounding of expression to break ties.
    rank = (2 * rankdata(u, axis=1, method="average")).astype(int)
    return [
        dict(
            cluster=k,
            subtype=s,
            type=types[i],
            n=n,
            color=atlas._DISPLAY["classes"][types[i]],
            rank=rank[i].tolist(),
        )
        for i, (k, s, n, *_) in enumerate(rows)
    ]


def example(keys):
    samplecols = [np.where((projects == p) & (ind == clusters[k]))[0][0] for p, k in keys]
    a = data[:, cols[samplecols], :]
    idx = np.where(np.all(a[:, :, 1] > 0, axis=1))[0]
    with (HERE / "demo47.tsv").open("w") as f:
        f.write("Gene\t" + "\t".join(f"Cluster_{i + 1}" for i in range(len(keys))) + "\n")
        for j in idx:
            f.write(
                symbols[j] + "\t" + "\t".join(f"{v:.7g}" for v in (a[j, :, 0] / a[j, :, 1])) + "\n"
            )
    return [
        dict(
            label=f"Cluster_{i + 1}",
            project=atlas._STUDIES[p]["project"],
            cluster=k,
            type=types[clusters[k]],
            n=int(counts[samplecols[i]]),
        )
        for i, (p, k) in enumerate(keys)
    ]


def main():
    programs = portal_programs()
    S, N, _ = agg()
    marker_ix = markers(S, N)
    print("marker genes", len(marker_ix), flush=True)
    refgens = [symbols[i] for i in marker_ix]
    checks = (N[:, marker_ix] / profiles[:, None]).min()
    metadata = dict(
        atlas="reference atlas named analysis set",
        profiles=23031807,
        cells=18770949,
        nuclei=4260858,
        studies=260,
        sources=240,
        types=33,
        clusters=258,
        labels=len(set(r[1] for r in rows)),
        minCoverage=float(checks),
        matrix="Measured-profile mean log1p counts per 10,000",
        signatures="HiMOHub consensus genes",
        reference="Within-cluster double midranks",
        demo=example([(0, "T.06"), (0, "Fibroblast.11"), (0, "Epithelial.10"), (0, "Plasma.04")]),
    )
    ref = dict(
        version="47.1",
        meta=metadata,
        programs=programs,
        genes=refgens,
        clusters=centers(S, N, marker_ix),
    )
    print(metadata, flush=True)
    write("reference47.json", ref)
    np.savez(HERE / "verify_aggregate.npz", S=S[:, marker_ix], N=N[:, marker_ix], ix=marker_ix)


if __name__ == "__main__":
    main()
