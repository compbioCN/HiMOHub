"""Independent export comparisons for de-identified RDS and H5AD files."""

from pathlib import Path
import sys, zipfile, json, tempfile, subprocess, csv, os
import h5py, numpy as np

W = Path(__file__).resolve().parent
sys.path.insert(0, str(W.parent))
import seurat_service30 as service

genes = "LYZ S100A8 IFIT3 HLA-DRA ACTB B2M COL1A1 LST1 TCF7 TRAC CD3D CXCL8 IFITM3 CEACAM6 VIM RPLP0".split()
for i in map(int, sys.argv[1:]):
    p = service.path(i)
    parts = json.loads((W / "checks" / f"{i}.json").read_text())["parts"]
    with tempfile.TemporaryDirectory(dir=W) as tmp, h5py.File(W.parent / "h5ad" / f"{i}.h5ad") as h:
        d = Path(tmp)
        allg = list(h["var/_index"].asstr()[:])
        step = 0
        for part in parts:
            if p.suffix == ".zip":
                with zipfile.ZipFile(p) as z:
                    f = Path(z.extract(part["file"], d))
            else:
                f = p
            subprocess.run(
                ["Rscript", "--vanilla", str(W / "crosscheck.R"), str(f), tmp, *genes], check=True
            )
            if p.suffix == ".zip":
                f.unlink()
            with (d / "obs.tsv").open() as src:
                obs = list(csv.DictReader(src, delimiter="\t"))
            n = part["n"]
            end = step + n
            assert n == len(obs)
            for k in obs[0]:
                if k == "cell":
                    labels = h["obs/_index"].asstr()[step:end]
                else:
                    labels = h[f"obs/{k}/categories"].asstr()[:][h[f"obs/{k}/codes"][step:end]]
                assert np.array_equal(labels, [r[k] for r in obs]), k
            sel = (d / "genes.txt").read_text().splitlines()
            expr = np.fromfile(d / "expr.bin", "<f4").reshape(n, len(sel))
            xy = np.fromfile(d / "xy.bin", "<f4").reshape(2, n).T
            assert np.array_equal(xy, h["obsm/X_umap"][step:end])
            units = (d / "units.txt").read_text().splitlines()
            cols = [list(h["uns/unit_names"].asstr()[:]).index(k) for k in units]
            counts = np.fromfile(d / "features.bin", "<i4").reshape(len(units), len(sel))
            for pos, key in enumerate(sel):
                j = allg.index(key)
                assert np.array_equal(h["varm/n_source_features"][j, :][cols], counts[:, pos])
                a, b = h["X/indptr"][j : j + 2]
                expected = np.zeros(len(h["obs/_index"]), dtype="f4")
                expected[h["X/indices"][a:b]] = h["X/data"][a:b]
                assert np.array_equal(expected[step:end], expr[:, pos]), key
            print(i, part["part"], n, len(sel), expr.size, "aligned", flush=True)
            step = end
        assert step == len(h["obs/_index"])
