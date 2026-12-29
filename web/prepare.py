"""Stage the web release without writing to its source tree or the data store."""

import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
import sys

from build_workspace import materialize

HERE = Path(__file__).resolve().parent
DATA = frozenset(
    ".tsv .txt .csv .json .jsonl .gz .npy .npz .bin .h5ad .h5 .zip .xlsx .gmt .sqlite .db "
    ".rds .tsv.gz .parquet .bw .bigwig .png .jpg .jpeg .webp .tif .tiff .mtx .f32 .u16 .idx".split()
)


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def safe_relative(text):
    path = Path(text)
    if (
        not path.parts
        or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", path.parts[0])
        or any(part.startswith(".") for part in path.parts)
        or "\\" in text
    ):
        raise ValueError(f"Invalid resource path {text!r}")
    return path


def resources():
    """Read the server startup inventory and the worker input inventory."""
    result = {}
    for manifest in ("startup.tsv", "workspace_inputs.tsv"):
        for row in rows(manifest):
            path = safe_relative(row["path"])
            if (
                path.suffix.lower() not in DATA
                and str(path) != "single_cell/workbook/Program_landscape.html"
            ):
                raise ValueError(f"Invalid data type in {manifest} for {path}")
            size = int(row["bytes"])
            if result.setdefault(path, size) != size:
                raise ValueError(f"Conflicting file sizes for {path}")
    return result


def extra_files(folder):
    """Allow additional data for on-demand endpoints from a data-only export."""
    for entry in sorted(folder.rglob("*")):
        if entry.is_symlink():
            raise ValueError(f"Symlink in data export {entry}")
        if entry.is_file():
            relative = safe_relative(str(entry.relative_to(folder)))
            if relative.suffix.lower() not in DATA:
                raise ValueError(f"Unexpected file type in export {relative}")
            yield relative, entry


def stage(output, data_root, extra=None, check=False):
    wanted = resources()
    issues = []
    files = {}
    for relative, size in wanted.items():
        src = data_root / relative
        if not src.is_file() or src.stat().st_size != size:
            issues.append(f"{relative} ({size} bytes expected)")
        files[relative] = src
    if issues:
        raise ValueError(f"{len(issues)} missing or mismatched files\n" + "\n".join(issues[:10]))
    if extra:
        for path, src in extra_files(extra):
            if path in files:
                raise ValueError(f"Duplicate resource in feature export {path}")
            files[path] = src
    print(f"Checked {len(wanted)} input sizes and {len(files) - len(wanted)} optional files.")
    if check:
        return
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Choose a new runtime directory: {output}")
    if output.is_relative_to(HERE) or (extra and output.is_relative_to(extra)):
        raise ValueError("Keep the runtime outside the web source and feature export.")
    output.mkdir(parents=True)
    for src in [HERE / "frontend.tsv", *(HERE / row["path"] for row in rows("source.tsv"))]:
        rel = src.relative_to(HERE)
        if rel.name != "frontend.tsv":
            safe_relative(str(rel))
        if src.is_symlink() or not src.is_file():
            raise ValueError(f"Missing packaged source file {rel}")
        dst = output / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    for rel, src in files.items():
        dst = output / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.symlink_to(src.resolve(strict=True))
    kernel = output / "backend/portal/partners30.cpp"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-fPIC",
            "-shared",
            str(kernel),
            "-o",
            str(kernel.with_suffix(".so")),
        ],
        check=True,
    )
    materialize(output)
    for row in rows("frontend.tsv"):
        rel = safe_relative(row["path"])
        if not (output / rel).is_file():
            raise ValueError(f"Missing asset for {row['route']}: {rel}")
    print(f"Entry point: {output / 'backend/portal31/server31.py'}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--data-root", required=True, type=Path, help="Study data store matching startup.tsv and workspace_inputs.tsv"
    )
    parser.add_argument(
        "--extra", type=Path, help="Optional trusted data-only tree for on-demand routes"
    )
    parser.add_argument("--check", action="store_true", help="Only check data paths and file sizes")
    args = parser.parse_args()
    if not args.check and not args.output:
        parser.error("--output is required to create a runtime")
    try:
        stage(
            args.output.absolute() if args.output else None,
            args.data_root.resolve(strict=True),
            args.extra.resolve(strict=True) if args.extra else None,
            args.check,
        )
    except (ValueError, OSError) as error:
        sys.exit(str(error))
