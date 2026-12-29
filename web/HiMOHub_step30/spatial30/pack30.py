"""Full section downloads. scipy-compatible CSR/CSC archives, no participant labels."""

from pathlib import Path
import json, zipfile, io, numpy as np, os, sys, multiprocessing as mp

H = Path(__file__).resolve().parent


def pack(p):
    out = p / "HiMOHub.zip"
    if out.exists():
        return
    t = p / "matrix.part"
    meta = json.loads((p / "result.json").read_text())
    with zipfile.ZipFile(t, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1) as f:
        for name in (
            "map.npz",
            "genes.npy",
            "weights.npy",
            "domains.npy",
            "result.json",
            "reference.json",
            "association.json",
            "lr.json",
            "svg.npz",
            "graph.npz",
            "tissue.png",
            "image_xy.npy",
        ):
            if (p / name).exists():
                f.write(p / name, arcname=name)
        # Embed uncompressed .npz in the same compressed stream without building the sparse matrix
        with f.open("expression.npz", "w", force_zip64=True) as s:
            with zipfile.ZipFile(s, "w", compression=zipfile.ZIP_STORED) as z:
                for name, new in [("data", "data"), ("ind", "indices"), ("ptr", "indptr")]:
                    z.write(p / (name + ".npy"), arcname=new + ".npy")
                for val, new in [
                    (np.asarray([meta["n"], meta["genes"]]), "shape"),
                    (np.asarray(b"csc"), "format"),
                ]:
                    b = io.BytesIO()
                    np.save(b, val)
                    z.writestr(new + ".npy", b.getvalue())
        f.writestr(
            "README.txt",
            """HiMOHub spatial section
Python example
    import numpy as np, scipy.sparse as sp, json
    X=sp.load_npz('expression.npz')
    symbols=np.load('genes.npy')
    map_data=np.load('map.npz')
    assert X.shape==(len(map_data['depth']),len(symbols))
    xy=map_data['display']
    A=sp.load_npz('graph.npz')
    svg=np.load('svg.npz')
    tested=symbols[svg['index']]
    weights=np.load('weights.npy')
    labels=json.load(open('association.json'))['atlas']['names']
Rows are positions. Columns are unique gene names. X stores integer counts. Raw depth and richness
include all measured features before ambiguous names are removed. Coordinates in map.npz are indexed
like X. For isolated fields xy stores local positions and display stores their placement in the section.
Empty native labels and mt values when result.json mt is zero mean that layer was not measured.
Domains use zero-based cluster IDs. Reference coefficients are relative scores, not cell fractions.
Reference projects and marker genes are in reference.json. Association r and fold are in matrix order.
The SVG table is ranked by Moran's I, with per-section approximate randomization-null P and BH q.
LR arrays list ligand, receptor, ligand-positive positions, receptor-positive positions, oriented edges
with both, average oriented edge product, ratio to marginal product, and marginal product. Complex
subunits are joined by underscores. These are exploratory scores, not evidence of signaling activity.
The tissue image and image coordinates are included only if a registered image is available.
Do not count spatial positions as independent patients. See the spatial page for assay-specific methods.
""",
        )
    t.replace(out)
    print(p.name, out.stat().st_size, flush=True)


if __name__ == "__main__":
    with mp.get_context("fork").Pool(4) as pool:
        pool.map(pack, [p.parent for p in (H / "data").glob("*/result.json")], chunksize=1)
