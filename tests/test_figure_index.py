"""Verify publication numbering and exercise the checker without external data."""

import csv
import hashlib
import io
import re
import subprocess
import sys
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "software/analysis"
GUIDE = ROOT / "docs/figures.md"
INDEX = STUDY / "publication_figures/figures.tsv"
sys.path.insert(0, str(ROOT / "tools"))
import export_figures as exporter
import verify_submission as checker


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class FigureIndexTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read_rows(INDEX)

    def test_reading_order_and_supplementary_software(self):
        expected = [
            f"{prefix}{n}"
            for prefix, total in (("Fig", 7), ("EDFig", 10), ("SupFig", 35))
            for n in range(1, total + 1)
        ]
        self.assertEqual([r["key"] for r in self.rows], expected)
        self.assertEqual(checker.index(), self.rows)
        numbers = read_rows(STUDY / "Figure_numbers.tsv")
        self.assertEqual(
            numbers, read_rows(ROOT / "software/Cross_tissue_analysis/Figure_numbers.tsv")
        )
        for row, number in zip(self.rows, numbers, strict=True):
            with self.subTest(figure=row["key"]):
                self.assertEqual(row["figure"], number["Manuscript figure"])
                self.assertEqual(row["title"], number["Title"])
                self.assertEqual(row["source_workbook"], number["Source workbook"])
                for field in ("workbook_sha256", "final_sha256"):
                    self.assertRegex(row[field], r"^[a-f0-9]{64}$")
                for value in row["source_sheets"].split(" | "):
                    self.assertGreater(int(value), 0)

    def test_zenodo_correspondence(self):
        # Current panels in manuscript order, including panels drawn from other figures.
        expected = [
            ("Fig1 | SupFig35", "A–E | F"),
            ("Fig2", "A–C"),
            ("Fig3 | EDFig6", "A–E | F–G"),
            ("Fig5 | Fig6", "A–G | H–I"),
            ("EDFig7 | Fig7", "A–B | C–G"),
            ("Fig4", "A–F"),
            ("Fig8", "A–E"),
        ]
        expected.extend((f"EDFig{i}", "all") for i in (1, 10, 2, 5, 6, 7, 4, 3, 8, 9))
        expected.extend((f"SupFig{i}", "all") for i in range(1, 36))
        self.assertEqual([(r["archive_keys"], r["archive_panels"]) for r in self.rows], expected)
        previous = read_rows(INDEX.with_name("legacy_figures.tsv"))
        keys = [key for r in self.rows for key in r["archive_keys"].split(" | ")]
        self.assertEqual(len(keys), 56)
        self.assertEqual(set(keys), {r["key"] for r in previous})
        for row in self.rows:
            with self.subTest(figure=row["key"]):
                for field in ("analysis_key", "archive_sheet_no", "archive_tables"):
                    self.assertEqual(
                        len(row[field].split(" | ")), len(row["archive_keys"].split(" | "))
                    )
                for name in row["archive_tables"].split(" | "):
                    self.assertRegex(name, r"^tables/\w+/\d+_[\w-]+\.tsv$")
                for value in row["archive_sheet_no"].split(" | "):
                    self.assertGreater(int(value), 0)

    def test_guide_lists_each_workbook_archive_key_and_analysis(self):
        guide = GUIDE.read_text(encoding="utf-8")
        for uri in re.findall(r"\]\(([^)]+)\)", guide):
            if not uri.startswith(("https://", "#")):
                self.assertTrue((GUIDE.parent / uri.split("#")[0]).exists(), uri)
        entries = [s for s in guide.splitlines() if re.match(r"^\| `\w+\.pdf`", s)]
        self.assertEqual(len(entries), len(self.rows))
        for row, line in zip(self.rows, entries, strict=True):
            with self.subTest(figure=row["key"]):
                self.assertIn(f"`{Path(row['output']).name}`", line)
                self.assertIn(f"`{row['source_workbook']}`", line)
                for key in row["archive_keys"].split(" | "):
                    self.assertIn(f"`{key}`", line)
                links = {
                    (GUIDE.parent / uri).resolve() for uri in re.findall(r"\]\(([^)]+)\)", line)
                }
                for target in links:
                    self.assertTrue(target.is_relative_to(ROOT) and target.is_file(), target)
                for item in row["analysis_sources"].split(" | "):
                    self.assertIn((STUDY / item).resolve(), links)
                self.assertTrue(
                    any((STUDY / p).resolve() in links for p in row["sources"].split(" | "))
                )

    def test_export_inputs_and_assembly_links(self):
        guide = GUIDE.read_text(encoding="utf-8")
        inputs = read_rows(exporter.ASSEMBLY / "inputs.tsv")
        required = {r["key"] for r in read_rows(INDEX.with_name("legacy_figures.tsv"))} - {"Fig2"}
        self.assertCountEqual([r["key"] for r in inputs], required)
        self.assertEqual(exporter.EXTRA, {"Fig3": "EDFig5", "Fig5": "EDFig6"})
        self.assertEqual(exporter.MAIN["Fig2"][1], [])
        self.assertEqual(exporter.MAIN["Fig6"], (None, ["Fig4"]))
        for entry in inputs:
            self.assertEqual(Path(entry["path"]).name, entry["key"] + ".pdf")
            self.assertRegex(entry["sha256"], r"^[a-f0-9]{64}$")
        for row in self.rows[:7]:
            name, plates = exporter.MAIN[row["key"]]
            self.assertLessEqual(set(plates), set(row["archive_keys"].split(" | ")))
            if name:
                script = f"publication_figures/assembly/{name}.py"
                self.assertIn(script, row["sources"].split(" | "))
                self.assertIn(f"](../software/analysis/{script})", guide)

    def test_missing_panels_and_wrong_paths_are_rejected(self):
        with TemporaryDirectory() as temp:
            manifest = Path(temp) / "figures.tsv"
            for change in (
                {"archive_panels": "A–E"},
                {"output": "Figures/Fig8.pdf"},
                {"analysis_sources": "missing.py"},
                {"sources": "missing.py"},
            ):
                with self.subTest(change=change), patch.object(checker, "INDEX", manifest):
                    with manifest.open("w", encoding="utf-8", newline="") as stream:
                        writer = csv.DictWriter(stream, fieldnames=self.rows[0], delimiter="\t")
                        writer.writeheader()
                        writer.writerow(self.rows[0] | change)
                        writer.writerows(self.rows[1:])
                    with self.assertRaises(ValueError):
                        checker.index()


class SubmissionCheckerTests(unittest.TestCase):
    def test_figure_selector_and_invalid_command_lines(self):
        with TemporaryDirectory() as folder:

            def run(*args):
                return subprocess.run(
                    [sys.executable, "-B", "-S", ROOT / "tools/verify_submission.py", *args],
                    cwd=folder,
                    capture_output=True,
                    text=True,
                )

            result = run("--figure", "Fig6")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Fig6.xlsx", result.stdout)
            self.assertIn("tables/Fig4/05_AC_replication.tsv", result.stdout)
            for args in (
                ("--figure", "Fig8"),
                ("--replay",),
                ("--replay", "--source-data", folder, "--figure", "Fig6"),
            ):
                with self.subTest(args=args):
                    result = run(*args)
                    self.assertEqual(result.returncode, 2)
                    self.assertNotIn("Traceback", result.stderr)

    def test_sheet_bounds_and_file_digests(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            book = root / "Fig1.xlsx"
            pdf = root / "Figures/Fig1.pdf"
            pdf.parent.mkdir()
            pdf.write_bytes(b"synthetic PDF fixture")
            with ZipFile(book, "w") as archive:
                archive.writestr(
                    "xl/workbook.xml",
                    '<workbook xmlns="urn:example"><sheets><sheet name="A"/>'
                    '<sheet name="B"/></sheets></workbook>',
                )
            row = dict(
                source_workbook=book.name,
                workbook_sha256=digest(book),
                source_sheets="1 | 2",
                output="Figures/Fig1.pdf",
                final_sha256=digest(pdf),
            )
            checker.verify_files(row, source=root, submission=root)
            for change in (
                {"source_sheets": "0"},
                {"source_sheets": "1 | 3"},
                {"workbook_sha256": "0" * 64},
                {"final_sha256": "0" * 64},
            ):
                with self.subTest(change=change), self.assertRaises(ValueError):
                    checker.verify_files(row | change, source=root, submission=root)

    def test_archive_resolves_shared_tables_by_key_and_sheet(self):
        # Two workbook keys refer to the same export, under a third key's directory.
        row = checker.select("Fig7")[0]
        path = "tables/T9/27_AB_site_ranking.tsv"
        with TemporaryDirectory() as folder:
            archive = Path(folder) / "data.zip"
            with ZipFile(archive, "w") as package:
                package.writestr(
                    "table_index.tsv",
                    "key\tsheet_no\trelative_path\n"
                    f"T9\t27\t{path}\nFig8\t12\t{path}\nFig8\t13\ttables/missing.tsv\n",
                )
                package.writestr(path, b"example\n")
            with (
                patch.object(checker, "ZENODO_SHA256", digest(archive)),
                redirect_stdout(io.StringIO()),
            ):
                checker.verify_archive(archive, [row])
                for change in (
                    {"archive_keys": "T9"},
                    {"archive_sheet_no": "27"},
                    {"archive_sheet_no": "13", "archive_tables": "tables/missing.tsv"},
                ):
                    with self.subTest(change=change), self.assertRaises(ValueError):
                        checker.verify_archive(archive, [row | change])
                with ZipFile(archive, "a") as package:
                    package.writestr("changed", b"1")
                with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                    checker.verify_archive(archive, [row])


if __name__ == "__main__":
    unittest.main()
