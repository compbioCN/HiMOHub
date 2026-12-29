"""Offline checks of the released totals and synthetic archive access."""

import csv
import json
from contextlib import closing
from pathlib import Path
import sqlite3
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

STEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STEP))

from release import figure_selection as selection
from release import open_atlas as reader


class AtlasTests(unittest.TestCase):
    def test_published_selection(self):
        directory = STEP / "release"
        with patch.object(selection, "ROOT", directory):
            named = selection.allowed_clusters()
            for level in ("global", "assigned"):
                self.assertEqual(named, selection.allowed_clusters(level))
            with self.assertRaises(ValueError):
                selection.allowed_clusters("archive")

        totals = json.loads((directory / "analysis_counts.json").read_text())
        self.assertEqual(totals["profiles"], 23_031_807)
        self.assertEqual(totals["modality"], {"cell": 18_770_949, "nucleus": 4_260_858})
        self.assertEqual(totals["clusters"], len(named))
        self.assertEqual(totals["display_names"], len({x["name"] for x in named.values()}))
        for mode, total in totals["modality"].items():
            self.assertEqual(sum(int(x[mode]) for x in named.values()), total)

        with (STEP / "report/Atlas_global_lineages.tsv").open() as stream:
            plotted = {
                r["lineage"]: int(r["profiles"]) for r in csv.DictReader(stream, delimiter="\t")
            }
        self.assertEqual(len(plotted), 33)
        self.assertEqual(set(plotted), {x["lineage"] for x in named.values()})
        for lineage, count in plotted.items():
            self.assertEqual(
                count, sum(int(r["n"]) for r in named.values() if r["lineage"] == lineage)
            )

    def test_analysis_views(self):
        with TemporaryDirectory() as tmp, patch.object(reader, "root", Path(tmp)):
            with closing(sqlite3.connect(Path(tmp) / "HiMOHub_atlas.sqlite")) as db:
                db.executescript("""
                    CREATE TABLE cluster(cluster,kind,confidence,lineage,n,cell,nucleus,"case",control);
                    INSERT INTO cluster VALUES
                      ('A.01','named_cluster','high','A',1,1,0,1,0),
                      ('A.02','named_cluster','moderate','A',2,1,1,1,1),
                      ('A.03','named_cluster','low','A',4,4,0,0,4),
                      ('A.00','unresolved_pool','moderate','A',8,0,8,8,0);
                    CREATE TABLE profile_stratum(cluster,project,n,mode,donor);
                    INSERT INTO profile_stratum VALUES
                      ('A.01','example',1,'cell','group'),
                      ('A.02','example',1,'cell','group'),
                      ('A.02','example',1,'nucleus',''),
                      ('A.03','example',4,'cell',''),
                      ('A.00','example',8,'nucleus','');
                """)
            with closing(reader.summary()) as db:
                for table in ("analysis_strata", "analysis_lineages", "analysis_clusters"):
                    self.assertEqual(db.execute(f"SELECT SUM(n) FROM {table}").fetchone(), (3,))
                self.assertEqual(
                    db.execute("SELECT * FROM analysis_projects").fetchall(),
                    [("example", 3, 2, 1, 1)],
                )
                with self.assertRaises(sqlite3.OperationalError):
                    db.execute("CREATE TABLE unwanted(x)")

    def test_synthetic_h5ad(self):
        import anndata as ad
        import numpy as np
        import pandas as pd
        from scipy.sparse import csr_matrix

        # Row 1 is low confidence, row 2 carries a different cluster's subtype.
        # Only the first and last rows have consistent, eligible assignments.
        obs = pd.DataFrame(
            {
                "cluster": ["A.01", "A.03", "A.01", "A.02"],
                "subtype": ["First", "Low", "Second", "Second"],
                "lineage": ["A"] * 4,
                "confidence": ["high", "low", "high", "moderate"],
            },
            index=["r0", "r1", "r2", "r3"],
        ).astype("category")
        data = ad.AnnData(X=csr_matrix(np.eye(4, dtype="f4")), obs=obs)
        data.obsm["X_umap"] = np.arange(8).reshape(4, 2)
        accepted = {
            "A.01": dict(lineage="A", name="First", confidence="high"),
            "A.02": dict(lineage="A", name="Second", confidence="moderate"),
        }
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            data.write_h5ad(directory / "HiMOHub.h5ad")
            # The synthetic H5AD stores its matrix locally. A tiny standalone
            # file exercises the separate integrity check for missing blocks.
            (directory / "expression_blocks.tsv").write_text("file\tbytes\nblock\t1\n")
            with (
                patch.object(selection, "ROOT", directory),
                patch.object(reader, "root", directory),
                patch.object(selection, "allowed_clusters", return_value=accepted),
                patch.object(selection, "EXPECTED_N", 2),
            ):
                with self.assertRaises(OSError):
                    reader.check_files()
                (directory / "block").write_bytes(b"x")
                self.assertEqual(reader.fetch(1, 3).shape, (0, 4))
                with self.assertRaises(ValueError):
                    reader.fetch(-1, 1)
                block = reader.fetch(0, 4)
                self.assertEqual(list(block.obs_names), ["r0", "r3"])
                self.assertTrue(np.array_equal(block.X.toarray(), np.eye(4)[[0, 3]]))
                self.assertTrue(np.array_equal(block.obsm["X_umap"], data.obsm["X_umap"][[0, 3]]))
                self.assertEqual(reader.fetch(0, 4, archive=True).shape, (4, 4))
                backed = reader.open_atlas()
                try:
                    self.assertTrue(backed.isbacked)
                    self.assertEqual(list(backed.obs_names), ["r0", "r3"])
                finally:
                    backed.file.close()


if __name__ == "__main__":
    unittest.main()
