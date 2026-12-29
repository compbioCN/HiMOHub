"""Check workbook routing before loading external data or scientific libraries."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SOFTWARE = Path(__file__).resolve().parents[1] / "software"
CHECK = SOFTWARE / "analysis/check_source_data.py"
PREPARE = SOFTWARE / "Cross_tissue_analysis/prepare_extended.py"
WORKBOOKS = (
    "Fig1.xlsx", "Fig3.xlsx", "SupFig34.xlsx", "EDFig4.xlsx", "SupFig20.xlsx",
    "SupFig4.xlsx", "SupFig7.xlsx", "SupFig11.xlsx", "SupFig15.xlsx",
)


class SourceDataTests(unittest.TestCase):
    def diagnostic(self, script, files=(), flags=()):
        with TemporaryDirectory() as root:
            for name in files:
                (Path(root) / name).touch()
            result = subprocess.run(
                [sys.executable, "-B", "-S", *flags, script, root],
                capture_output=True, text=True, cwd=root,
            )
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertNotIn("Traceback", result.stderr)
            return result.stderr

    def test_missing_workbooks_are_reported_together(self):
        diagnostic = self.diagnostic(CHECK)
        for name in WORKBOOKS:
            self.assertIn(name, diagnostic)
        self.assertNotIn("EDFig5.xlsx", diagnostic)

    def test_recurrence_requires_both_workbooks(self):
        diagnostic = self.diagnostic(CHECK, set(WORKBOOKS) - {"SupFig34.xlsx"})
        self.assertIn("SupFig34.xlsx", diagnostic)
        self.assertNotIn("Fig3.xlsx", diagnostic)

    def test_chromatin_and_lineage_workbooks_are_distinct(self):
        files = set(WORKBOOKS) - {"EDFig4.xlsx"}
        self.assertIn("EDFig4.xlsx", self.diagnostic(CHECK, files | {"EDFig5.xlsx"}))
        self.assertIn("EDFig5.xlsx", self.diagnostic(PREPARE, [*WORKBOOKS, "SupFig28.xlsx"]))
        self.assertIn("SupFig28.xlsx", self.diagnostic(PREPARE, ["EDFig5.xlsx"]))

    def test_optimized_python_cannot_skip_assertions(self):
        for script in (CHECK, PREPARE):
            with self.subTest(script=script.name):
                self.assertIn("assertions", self.diagnostic(script, flags=["-O"]))


if __name__ == "__main__":
    unittest.main()
