"""Run locally. Set HIMOHUB_TEST_WORKER=1 for cross-format worker comparisons."""

import gzip
import json
import os
from pathlib import Path
import stat
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from formats51 import FormatError, MAX_BYTES, MAX_CELLS, MAX_NNZ, read_query
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

EXAMPLES = Path(__file__).resolve().parent / "examples51"
ARRAY = np.array([[1, 0, 4], [0, 2, 0]], dtype=np.float32)


def adata(x):
    obs = pd.DataFrame(index=pd.Index(["cell1", "cell2"], name="barcode"))
    var = pd.DataFrame(
        {"gene_symbol": pd.Categorical(["LYZ", "MS4A1", "KIT"])},
        index=pd.Index(["a", "b", "c"], name="ensemble"),
    )
    return ad.AnnData(x, obs=obs, var=var)


def zipped(
    path,
    *,
    prefix="filtered/",
    symlink=False,
    bad_coord=None,
    gzip_files=False,
    duplicate_id=False,
    other_file=False,
):
    body = bad_coord or "3 2 3\n1 1 1\n3 1 4\n2 2 2\n"
    data = {
        "matrix.mtx": "%%MatrixMarket matrix coordinate integer general\n%\n" + body,
        "barcodes.tsv": "cell1\ncell1\n" if duplicate_id else "cell1\ncell2\n",
        "features.tsv": "a\tLYZ\tGene Expression\nb\tMS4A1\tGene Expression\nc\tKIT\tAntibody Capture\n",
    }
    with zipfile.ZipFile(path, "w") as z:
        for key, value in data.items():
            info = zipfile.ZipInfo(prefix + key + (".gz" if gzip_files else ""))
            if symlink:
                info.external_attr = (stat.S_IFLNK | 0o777) << 16
            raw = value.encode()
            z.writestr(info, gzip.compress(raw) if gzip_files else raw)
        if other_file:
            z.writestr("other.txt", "unexpected")


class CheckFormats(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.worker = os.getenv("HIMOHUB_TEST_WORKER") == "1"
        cls.results = []
        if cls.worker:
            cls.expected = cls.worker_result("H5AD", EXAMPLES / "demo.h5ad")

    @classmethod
    def worker_result(cls, name, path):
        import api51

        res = json.loads(api51.run(path.resolve()))
        meta = res["meta"]
        fields = {key: meta.pop(key) for key in ("format", "source")}
        cls.results.append(
            dict(
                input=name,
                **fields,
                mapped=meta["mapped"],
                status=meta["status"],
                all_other_output_equal=res == getattr(cls, "expected", res),
            )
        )
        return res

    @classmethod
    def tearDownClass(cls):
        if cls.worker:
            target = EXAMPLES.parents[1] / "audit/worker_formats51.json"
            target.write_text(json.dumps(cls.results, indent=2) + "\n")

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.p = self.work / "query.h5ad"
        self.z = self.work / "query.zip"

    def test_examples(self):
        a = read_query(EXAMPLES / "demo.h5ad")
        self.assertEqual((a.X.shape, a.X.nnz, int(a.X.sum())), ((120, 37478), 298520, 789867))
        for ext in ("zip", "h5"):
            b = read_query(EXAMPLES / f"demo.{ext}")
            self.assertEqual((b.genes, b.cells, b.scale), (a.genes, a.cells, "counts"))
            self.assertEqual((a.X != b.X).nnz, 0)
            self.assertTrue(sp.isspmatrix_csr(b.X))
            if self.worker:
                self.assertEqual(
                    self.expected,
                    self.worker_result("10x " + ext.upper(), EXAMPLES / f"demo.{ext}"),
                )

    def test_local_seurat_conversion(self):
        # Only the trusted, locally generated R fixture is passed to R here.
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                str(EXAMPLES / "seurat_to_10x.R"),
                str(EXAMPLES / "demo.rds"),
                str(self.z),
            ],
            check=True,
        )
        a, b = read_query(EXAMPLES / "demo.h5ad"), read_query(self.z)
        self.assertEqual(a.genes, b.genes)
        self.assertEqual((a.X != b.X).nnz, 0)
        self.assertEqual(b.cells, [f"Cell{i:05d}" for i in range(1, 121)])
        self.assertRaises(FormatError, read_query, EXAMPLES / "demo.rds")

    def test_seurat_legacy_and_split_layers(self):
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                "-e",
                """
            suppressPackageStartupMessages(library(SeuratObject))
            args <- commandArgs(TRUE)
            obj <- readRDS(args[1])
            options(Seurat.object.assay.version = "v3")
            legacy <- CreateSeuratObject(counts=LayerData(obj, layer="counts"))
            saveRDS(legacy, args[2])
            obj[["RNA"]] <- split(obj[["RNA"]], f=rep(c("part1","part2"), each=60))
            saveRDS(obj, args[3])
        """,
                str(EXAMPLES / "demo.rds"),
                str(self.work / "legacy.rds"),
                str(self.work / "split.rds"),
            ],
            check=True,
        )
        a = read_query(EXAMPLES / "demo.h5ad")
        for kind in ("legacy", "split"):
            p = self.work / (kind + ".rds")
            subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    str(EXAMPLES / "seurat_to_10x.R"),
                    str(p),
                    str(p.with_suffix(".zip")),
                    "--keep-cell-ids",
                ],
                check=True,
            )
            b = read_query(p.with_suffix(".zip"))
            self.assertEqual((a.genes, a.cells), (b.genes, b.cells))
            self.assertEqual((a.X != b.X).nnz, 0)
            if self.worker:
                self.assertEqual(
                    self.expected,
                    self.worker_result("Converted RDS " + kind, p.with_suffix(".zip")),
                )

    def test_seurat_sparse_from_R(self):
        # Write a minimal h5Seurat RNA structure from the R dgCMatrix slots, via hdf5r.
        p = self.work / "query.h5Seurat"
        subprocess.run(
            [
                "Rscript",
                "--vanilla",
                "-e",
                """
            suppressPackageStartupMessages(library(SeuratObject))
            library(hdf5r)
            args <- commandArgs(TRUE)
            obj <- readRDS(args[1])
            x <- LayerData(obj, layer="counts")
            h <- H5File$new(args[2], mode="w")
            h[["cell.names"]] <- colnames(x)
            a <- h$create_group("assays")$create_group("RNA")
            a[["features"]] <- rownames(x)
            c <- a$create_group("counts")
            h5attr(c, "dims") <- dim(x)
            c[["data"]] <- x@x
            c[["indices"]] <- x@i
            c[["indptr"]] <- x@p
            h$close_all()
        """,
                str(EXAMPLES / "demo.rds"),
                str(p),
            ],
            check=True,
        )
        a, b = read_query(EXAMPLES / "demo.h5ad"), read_query(p)
        self.assertEqual((a.genes, a.cells), (b.genes, b.cells))
        self.assertEqual((a.X != b.X).nnz, 0)
        self.assertEqual((b.scale, b.source), ("counts", "assays/RNA/counts"))
        if self.worker:
            self.assertEqual(self.expected, self.worker_result("h5Seurat RNA layout via hdf5r", p))

    def test_seurat_dense(self):
        p = self.work / "query.h5Seurat"
        with h5py.File(p, "w") as h:
            h["cell.names"] = [b"cell1", b"cell2"]
            h["assays/RNA/features"] = [b"LYZ", b"MS4A1", b"KIT"]
            h["assays/RNA/data"] = np.log1p(ARRAY)
        a = read_query(p)
        self.assertEqual(a.scale, "lognorm")
        np.testing.assert_array_equal(a.X.toarray(), np.log1p(ARRAY))

    def test_anndata_orientations(self):
        for x in (sp.csr_matrix(ARRAY), sp.csc_matrix(ARRAY), ARRAY):
            with self.subTest(type=type(x)):
                adata(x).write_h5ad(self.p)
                q = read_query(self.p)
                self.assertEqual(q.genes, ["LYZ", "MS4A1", "KIT"])
                self.assertEqual(q.cells, ["cell1", "cell2"])
                self.assertEqual(q.scale, "counts")
                np.testing.assert_array_equal(q.X.toarray(), ARRAY)

    def test_count_layer_priority_and_scale(self):
        a = adata(np.log1p(ARRAY / ARRAY.sum(axis=1, keepdims=True) * 10000))
        a.write_h5ad(self.p)
        self.assertEqual(read_query(self.p).scale, "lognorm")
        a.layers["counts"] = sp.csr_matrix(ARRAY)
        a.write_h5ad(self.p)
        b = read_query(self.p)
        self.assertEqual((b.scale, b.source), ("counts", "layers/counts"))
        np.testing.assert_array_equal(b.X.toarray(), ARRAY)
        a.layers["counts"] = a.X
        a.write_h5ad(self.p)
        self.assertRaises(FormatError, read_query, self.p)

    def test_bad_scale(self):
        for value in (-1, np.nan, np.inf, 20.3, 2**25):
            a = adata(ARRAY.copy())
            a.X[0, 0] = value
            a.write_h5ad(self.p)
            self.assertRaises(FormatError, read_query, self.p)

    def test_bad_pointers(self):
        for key, data in (("indptr", [0, 4, 3]), ("indices", [0, 9, 1]), ("indices", [0, 0, 1])):
            adata(sp.csr_matrix(ARRAY)).write_h5ad(self.p)
            with h5py.File(self.p, "r+") as h:
                h["X/" + key][...] = data
            self.assertRaises(FormatError, read_query, self.p)

    def test_hdf5_external_references(self):
        for kind in ("soft", "external", "outside", "virtual"):
            adata(ARRAY).write_h5ad(self.p)
            with h5py.File(self.p, "r+") as h:
                if kind == "soft":
                    h["bad"] = h5py.SoftLink("/X")
                elif kind == "external":
                    h["bad"] = h5py.ExternalLink("forbidden.h5", "/X")
                elif kind == "outside":
                    h.create_dataset("bad", shape=(3,), dtype="f", external=[("private", 0, 12)])
                else:
                    layout = h5py.VirtualLayout((1,), dtype="f")
                    layout[:] = h5py.VirtualSource("missing.h5", "data", (1,))
                    h.create_virtual_dataset("bad", layout)
            with self.assertRaises(FormatError) as caught:
                read_query(self.p)
            self.assertNotIn("private", str(caught.exception))
            self.assertNotIn("forbidden", str(caught.exception))

    def test_reject_symlink_and_large_inputs(self):
        self.p.symlink_to(EXAMPLES / "demo.h5ad")
        self.assertRaises(FormatError, read_query, self.p)
        with self.z.open("wb") as f:
            f.truncate(MAX_BYTES + 1)
        self.assertRaises(FormatError, read_query, self.z)
        large = self.work / "large.h5ad"
        with h5py.File(large, "w") as h:
            h.create_dataset("obs/_index", shape=(MAX_CELLS + 1,), dtype="S1")
            h["var/_index"] = [b"x"]
            h["X"] = ARRAY
        self.assertRaises(FormatError, read_query, large)
        adata(sp.csr_matrix(ARRAY)).write_h5ad(large)
        with h5py.File(large, "r+") as h:
            del h["X/data"]
            h.create_dataset("X/data", shape=(MAX_NNZ + 1,), dtype="f", chunks=True)
        self.assertRaises(FormatError, read_query, large)

    def test_zip_gzip_feature_types(self):
        zipped(self.z, gzip_files=True)
        q = read_query(self.z)
        self.assertEqual(q.genes, ["LYZ", "MS4A1"])
        np.testing.assert_array_equal(q.X.toarray(), ARRAY[:, :2])
        with patch("formats51.MAX_MTX", 32):
            self.assertRaises(FormatError, read_query, self.z)

    def test_zip_unsafe_and_ambiguous_members(self):
        for options in (
            dict(prefix="../"),
            dict(prefix="/"),
            dict(prefix="C:/"),
            dict(symlink=True),
            dict(duplicate_id=True),
            dict(other_file=True),
        ):
            zipped(self.z, **options)
            self.assertRaises(FormatError, read_query, self.z)

    def test_zip_bad_matrix(self):
        for bad in (
            "3 2 30000001\n",
            "3 2 1\n0 1 1\n",
            "3 2 1\n1 1 0.5\n",
            "3 2 0\n",
            "3 2 1\n1 1 nan\n",
            "3 2 2\n1 1 1\n1 1 1\n",
        ):
            zipped(self.z, bad_coord=bad)
            self.assertRaises(FormatError, read_query, self.z)


if __name__ == "__main__":
    unittest.main(verbosity=2)
