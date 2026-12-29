"""Verify the figure index, current Source Data, submission PDFs and archived tables."""

import argparse
import csv
import hashlib
import io
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "software/analysis"
INDEX = STUDY / "publication_figures/figures.tsv"
ZENODO_SHA256 = "09f3a610b5d89fe8287fdccc3481f35bb175311cff2a510395eb0ece90dd537c"
GROUPS = {
    "Fig": (7, "Figures"),
    "EDFig": (10, "Extended_Data"),
    "SupFig": (35, "Supplementary_Figures"),
}


def fields(row, name):
    return row[name].split(" | ")


def expect(condition, message):
    if not condition:
        raise ValueError(message)


def index():
    with INDEX.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    files = {
        f"{prefix}{i}": f"{folder}/{prefix}{i}.pdf"
        for prefix, (n, folder) in GROUPS.items()
        for i in range(1, n + 1)
    }
    expect(
        [r["key"] for r in rows] == list(files),
        "Incorrect figure order or missing figure",
    )
    for row in rows:
        key = row["key"]
        expect(
            row["source_workbook"] == key + ".xlsx" and row["output"] == files[key],
            f"{key}: wrong output",
        )
        for field in ("analysis_sources", "sources"):
            for item in fields(row, field):
                path = (STUDY / item).resolve()
                expect(
                    path.is_relative_to(ROOT) and path.is_file(),
                    f"{key}: missing {item}",
                )
        counts = {
            len(fields(row, k))
            for k in (
                "archive_keys",
                "archive_panels",
                "archive_sheet_no",
                "archive_tables",
            )
        }
        expect(len(counts) == 1, f"{key}: incomplete archive references")
    return rows


def select(key=None):
    rows = index()
    if not key:
        return rows
    chosen = [r for r in rows if r["key"] == key]
    expect(chosen, f"Unknown figure {key}. Use Fig1, EDFig1 or SupFig1, for example.")
    return chosen


def verify_hash(path, wanted):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    expect(
        digest == wanted,
        f"SHA-256 mismatch for {path}. Expected {wanted}, found {digest}",
    )


def verify_files(row, source=None, submission=None):
    if source:
        book = source / row["source_workbook"]
        verify_hash(book, row["workbook_sha256"])
        with ZipFile(book) as data:
            sheets = ElementTree.fromstring(data.read("xl/workbook.xml")).findall(
                "./{*}sheets/{*}sheet"
            )
        for n in fields(row, "source_sheets"):
            expect(1 <= int(n) <= len(sheets), f"{book}: worksheet {n} missing")
    if submission:
        verify_hash(submission / row["output"], row["final_sha256"])


def verify_archive(path, rows):
    verify_hash(path, ZENODO_SHA256)
    with ZipFile(path) as archive:
        with archive.open("table_index.tsv") as raw:
            data = csv.DictReader(
                io.TextIOWrapper(raw, encoding="utf-8-sig"), delimiter="\t"
            )
            lookup = {
                (line["key"], int(line["sheet_no"])): line["relative_path"]
                for line in data
            }
        count = 0
        for row in rows:
            for old, n, name in zip(
                fields(row, "archive_keys"),
                fields(row, "archive_sheet_no"),
                fields(row, "archive_tables"),
                strict=True,
            ):
                expect(
                    lookup.get((old, int(n))) == name and name in archive.namelist(),
                    f"{row['key']}: cannot resolve {old}, sheet {n}, {name}",
                )
                count += 1
        print(f"Verified the original Zenodo ZIP and {count} worksheet references.")


def replay(source):
    """Check reported statistics and construct plotting inputs away from the source tree."""
    python = [sys.executable, "-B"]
    subprocess.run([*python, STUDY / "check_source_data.py", source], check=True)
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        driver = folder / "prepare_extended.py"
        shutil.copyfile(ROOT / "software/Cross_tissue_analysis" / driver.name, driver)
        for name in ("spatial", "regulation"):
            (folder / "cross_tissue" / name).mkdir(parents=True)
        subprocess.run([*python, driver, source], check=True, cwd=folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-data", type=Path, help="Directory of current XLSX files"
    )
    parser.add_argument(
        "--submission",
        type=Path,
        help="Directory containing Figures, Extended_Data and Supplementary_Figures",
    )
    parser.add_argument("--zenodo", type=Path, help="Original HiMOHub_derived_data.zip")
    parser.add_argument("--figure", help="One current figure key, e.g. Fig6")
    parser.add_argument(
        "--replay",
        action="store_true",
        help="Run statistical checks on nine workbooks and prepare five plotting tables",
    )
    args = parser.parse_args()
    if args.replay and (not args.source_data or args.figure):
        parser.error(
            "--replay requires the complete --source-data directory. Omit --figure."
        )
    try:
        rows = select(args.figure)
        for row in rows:
            verify_files(row, args.source_data, args.submission)
        print(
            f"Verified {len(rows)} figure entries"
            + (", workbooks" if args.source_data else "")
            + (", PDFs" if args.submission else "")
            + ".",
            flush=True,
        )
        if args.figure:
            print(rows[0]["title"])
            for name in (
                "source_workbook",
                "source_sheets",
                "analysis_sources",
                "sources",
                "archive_tables",
                "result",
                "output",
            ):
                print(name, rows[0][name], sep="  ")
        if args.zenodo:
            verify_archive(args.zenodo, rows)
        if args.replay:
            replay(args.source_data.resolve())
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
