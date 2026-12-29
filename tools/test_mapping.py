"""Exercise the mapper on synthetic count matrices. No patient profiles are read."""
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from import_reference import TARGET, verify

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy import sparse

MAPPER = TARGET.parent.parent
sys.path.insert(0, str(MAPPER))
from map_cells import main as map_cells
from engine51 import analyze
from replay import source_counts
import h5py


def synthetic(folder, genes, counts):
    cells = [f"synthetic_{i+1}" for i in range(len(counts))]
    with h5py.File(folder/"test.h5ad", "x") as f:
        f.create_dataset("obs/_index", data=np.asarray(cells, dtype="S"))
        f.create_dataset("var/_index", data=np.asarray(genes, dtype="S"))
        f.create_dataset("X", data=counts)
    with ZipFile(folder/"test.zip", "x") as f:
        f.writestr("features.tsv", "".join(f"f{i}\t{gene}\tGene Expression\n" for i, gene in enumerate(genes)))
        f.writestr("barcodes.tsv", "\n".join(cells)+"\n")
        edges = [f"{j+1} {i+1} {counts[i,j]}\n" for i,j in zip(*np.nonzero(counts))]
        f.writestr("matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n"
                   f"{len(genes)} {len(cells)} {len(edges)}\n" + "".join(edges))


def main():
    if not __debug__:
        sys.exit("Use Python with assertions enabled.")
    if not TARGET.is_file():
        sys.exit("First run python tools/import_reference.py with the local data archive.")
    verify(TARGET.read_bytes())
    source_counts()
    ref = json.loads((TARGET.parent / "reference51.json").read_text(encoding="utf-8"))
    with np.load(TARGET, allow_pickle=False) as data:
        means = data["means"].astype("f8")
    labels = [r["cluster"] for r in ref["atlas"]]
    own = analyze(sparse.csr_matrix(means), ref["genes"], labels, scale="lognorm")
    assert len(own["cells"]) == 258 and all(c["cluster"] == c["id"] for c in own["cells"])
    genes = list(dict.fromkeys([*ref["genes"], *(g for p in ref["programs"] for g in p["genes"])]))
    counts = np.zeros((4, len(genes)), dtype="i4")
    # Deterministic pseudo-counts from aggregate class profiles. Include an empty query as a control.
    counts[:3, :means.shape[1]] = np.rint(100 * np.expm1(means[[0, 70, 114]])).astype("i4")
    with TemporaryDirectory(prefix="himohub-test-") as tmp:
        folder = Path(tmp)
        synthetic(folder, genes, counts)
        results = []
        for ext in ("h5ad", "zip"):
            output = folder/ext
            map_cells([str(folder/f"test.{ext}"), "--out", str(output), "--json"])
            results.append(json.loads((output/"report.json").read_text(encoding="utf-8")))
        a, b = results
        for field in ("cells", "scores", "diseases", "programs", "types"):
            assert a[field] == b[field], field
        assert a["meta"]["mapped"] == 3 and a["meta"]["programs"] == 85
        assert all(row["x"] is not None and row["y"] is not None for row in a["cells"][:3])
        assert not a["cells"][3]["cluster"]
        norm = np.log1p(10000.0 * counts[:3] / counts[:3].sum(axis=1, keepdims=True))
        lookup = {g.upper(): i for i, g in enumerate(genes)}
        scores = np.column_stack([norm[:, [lookup[g.upper()] for g in p["genes"]]].mean(axis=1)
                                  for p in ref["programs"]])
        np.testing.assert_allclose(scores, a["scores"][:3], rtol=0, atol=5.1e-8)
    print("Verified centroid self-matches, synthetic H5AD/10x agreement, 255 program scores and one empty query.")


if __name__ == "__main__":
    main()
