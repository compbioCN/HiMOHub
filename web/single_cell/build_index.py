"""Read only merged, reference atlas-verified study aggregates. Re-index the gene browser."""

import os

os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")
import json, numpy as np, csv, time
from groups67 import BASE, rows

P = BASE / "markers"
D = BASE / "gene_index"
D.mkdir(exist_ok=True)
level = ("lineage", "subtype", "local")
genes = (BASE.parent / "cellular_landscape/perstudy/genes.txt").read_text().splitlines()
n = sum(len(rows(i, k)) for i in range(260) for k in level)
assert n == 21492
meta = []
f = open(D / "HiMOHub30_groups.tsv", "w")
tsv = csv.writer(f, delimiter="\t", lineterminator="\n")
tsv.writerow(
    "id project level group_index population profiles rest genes_tested higher_q05 top_by_Z status path".split()
)
many = np.load(BASE.parent / "backend/sc30/max_features.npy", mmap_mode="r")
for name, m in [("data", 3), ("rankings", 4)]:
    A = np.empty((n, m, len(genes)), dtype="f")
    pos = 0
    for i in range(260):
        stats = json.loads((P / "stats" / f"{i}.json").read_bytes())
        for k in level:
            group = rows(i, k)
            b = pos + len(group)
            if m == 3:
                with np.load(P / "data" / str(i) / (k + "_agg.npz")) as a:
                    for j, x in enumerate("snp"):
                        A[pos:b, j, :] = a[x].T
                assert sum(r["n"] for r in group) == stats["profiles"]
                meta.extend([i, k, r["label"], r["n"]] for r in group)
            else:
                table = np.load(P / "stats" / f"{i}_{k}.npy")
                A[pos:b] = table
                assert int(np.isfinite(table[:, 0]).sum()) == stats[k + "_tests"]
                for j, r in enumerate(group):
                    z, fc, lp, lq = table[j]
                    tested = np.isfinite(z)
                    sig = np.flatnonzero(tested & (z > 0) & (lq > -np.log10(0.05)))
                    top = sorted(sig, key=lambda t: -z[t])[:3]
                    tsv.writerow(
                        [
                            i,
                            stats["project"],
                            k,
                            j,
                            r["label"],
                            r["n"],
                            stats["profiles"] - r["n"],
                            tested.sum(),
                            len(sig),
                            " | ".join(genes[t] for t in top),
                            "Tested" if tested.any() else "Not tested",
                            f"/study?id={i}&tab=markers&group={k}&index={j}",
                        ]
                    )
            pos = b
    assert pos == n
    print(name, n, flush=True)
    with open(D / (name + ".tmp"), "wb") as out:
        np.lib.format.write_array_header_1_0(
            out, dict(descr="<f4", fortran_order=False, shape=(len(genes), n, m))
        )
        for j in range(0, len(genes), 128):
            A[:, :, j : j + 128].transpose(2, 0, 1).copy(order="C").tofile(out)
    (D / (name + ".tmp")).replace(D / (name + ".npy"))
    del A
    assert np.load(D / (name + ".npy"), mmap_mode="r").shape == (len(genes), n, m)
f.close()
(D / "labels.json").write_text(json.dumps(meta, ensure_ascii=False))
print("complete")
