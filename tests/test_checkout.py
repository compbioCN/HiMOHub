"""Standard-library tests for a clean checkout of HiMOHub."""
import csv
import io
import sys
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
import check
import import_reference
import score_demo


class TestCheckout(unittest.TestCase):
    def test_summary_counts(self):
        with redirect_stdout(io.StringIO()):
            for task in (check.atlas, check.lineage, check.pairs, check.spatial, check.sites, check.evaluate):
                with self.subTest(task=task.__name__):
                    task()

    def test_program_catalog(self):
        with score_demo.CATALOG.open(encoding="utf-8", newline="") as f:
            records = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(records), 1370)
        self.assertEqual(len({(r["gene"], r["program"]) for r in records}), len(records))
        a, b = score_demo.demo()
        self.assertEqual(len(a), 85)
        self.assertAlmostEqual(a["Interferon response"], 4.1045014, places=7)
        self.assertAlmostEqual(b["Interferon response"], 2.2000233, places=7)

    def test_reference_rejects_wrong_sizes(self):
        with TemporaryDirectory() as root:
            archive = Path(root) / "empty.zip"
            with zipfile.ZipFile(archive, "x") as z:
                z.writestr(import_reference.NAME, b"example")
            with self.assertRaises(ValueError):
                import_reference.load(archive, import_reference.NAME, import_reference.SIZE)
            with self.assertRaises(ValueError):
                import_reference.verify(b"example", 7, "a" * 64)


if __name__ == "__main__":
    unittest.main()
