"""Assemble a manuscript plate or the full set from checked source inputs."""

import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from verify_submission import STUDY, expect, select, verify_files, verify_hash

ASSEMBLY = STUDY / "publication_figures/assembly"
# Original plots embedded by each script. The recurrent-program plot is
# drawn entirely from the current workbook. Figure 6 reuses the full plate.
MAIN = {
    "Fig1": ("atlas", ["Fig1"]),
    "Fig2": ("programs", []),
    "Fig3": ("lineages", ["Fig3"]),
    "Fig4": ("composition", ["Fig5", "Fig6"]),
    "Fig5": ("spatial", ["Fig7"]),
    "Fig6": (None, ["Fig4"]),
    "Fig7": ("injury", ["Fig8"]),
}
EXTRA = {"Fig3": "EDFig5", "Fig5": "EDFig6"}


def compare(rendered, reference):
    import pymupdf as pdf

    with pdf.open(rendered) as actual, pdf.open(reference) as expected:
        expect(len(actual) == len(expected) > 0, f"{rendered}: page count differs")
        for i, page in enumerate(actual):
            other = expected[i]
            expect(page.rect == other.rect, f"{rendered}: page size differs")
            expect(
                page.get_pixmap(dpi=144).samples == other.get_pixmap(dpi=144).samples,
                f"{rendered}: page {i + 1} differs from reference at 144 dpi",
            )


def export(row, target, original, source, inputs):
    key = row["key"]
    script, keys = MAIN.get(key, (None, [row["archive_keys"]]))
    plates = [original / inputs[k]["path"] for k in keys]
    for k, path in zip(keys, plates):
        verify_hash(path, inputs[k]["sha256"])
    target.parent.mkdir(exist_ok=True, parents=True)
    if script:
        font_dir = Path(os.environ.get("ARIAL_DIR", ".")).resolve()
        for font in ("ARIAL.TTF", "ARIALBD.TTF"):
            expect(
                (font_dir / font).is_file(),
                f"Set ARIAL_DIR to a directory containing {font}",
            )
        env = dict(
            os.environ,
            HIMO_ORIGINAL=str(original),
            HIMO_SOURCE=str(source),
            ARIAL_DIR=str(font_dir),
        )
        subprocess.run(
            [sys.executable, "-B", ASSEMBLY / f"{script}.py"],
            check=True,
            cwd=target.parent,
            env=env,
        )
    elif key.startswith("EDFig"):
        import pymupdf as pdf

        with pdf.open(plates[0]) as plate:
            plate.set_metadata(
                dict(plate.metadata, title=f"{row['figure']} | {row['title']}")
            )
            plate.save(target)
    else:
        shutil.copyfile(plates[0], target)
    expect(target.is_file(), f"Missing output {target}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--original",
        type=Path,
        help="Folder containing the original Submission directory",
    )
    parser.add_argument(
        "--source-data", type=Path, required=True, help="Current Source_Data"
    )
    parser.add_argument(
        "--output", type=Path, required=True, help="New or empty export directory"
    )
    parser.add_argument(
        "--submission",
        type=Path,
        help="Current Submission directory for visual comparison",
    )
    parser.add_argument(
        "--figure", help="Current figure key, e.g. Fig2, EDFig4 or SupFig35"
    )
    args = parser.parse_args()
    rows = select(args.figure)
    if args.figure != "Fig2" and args.original is None:
        parser.error("--original is required for every plate except Fig2")
    original = (args.original or Path.cwd()).resolve()
    source = args.source_data.resolve()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    expect(
        not any(out.iterdir()),
        f"Choose a new or empty output folder, {out} contains files",
    )
    with (ASSEMBLY / "inputs.tsv").open(encoding="utf-8") as stream:
        inputs = {r["key"]: r for r in csv.DictReader(stream, delimiter="\t")}
    for row in rows:
        verify_files(row, source, args.submission)
        if row["key"] in EXTRA:
            verify_files(select(EXTRA[row["key"]])[0], source)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        for row in rows:
            target = Path(folder) / row["output"]
            export(row, target, original, source, inputs)
            if args.submission:
                compare(target, args.submission / row["output"])
            print(
                row["output"],
                "matched at 144 dpi" if args.submission else "exported",
                flush=True,
            )
        for row in rows:
            dest = out / row["output"]
            dest.parent.mkdir(exist_ok=True)
            with (
                (Path(folder) / row["output"]).open("rb") as src,
                dest.open("xb") as dst,
            ):
                shutil.copyfileobj(src, dst)
    print(f"Exported {len(rows)} plates to {out}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
