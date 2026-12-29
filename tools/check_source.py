"""Verify a HiMOHub checkout, its figure provenance and the portal source map."""

import argparse
import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "software/Study_scripts"
WEB = ROOT / "web"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def paths(rows, key):
    values = {row[key] for row in rows}
    require(len(rows) == len(values), f"Duplicate {key} in manifest")
    return values


def checksums(root):
    names = set()
    for row in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = row.split("  ", 1)
        path = root / name
        require(name not in names, f"Repeated entry {name}")
        require(
            path.resolve().is_relative_to(root) and not path.is_symlink(), f"Invalid path {name}"
        )
        require(path.is_file(), f"Missing {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == expected, f"Changed file {name}")
        names.add(name)
    return names


def verify_study(names):
    prefix = "software/Study_scripts/"
    included = {name.removeprefix(prefix) for name in names if name.startswith(prefix)}
    require(checksums(STUDY) | {"SHA256SUMS"} == included, "Study manifest differs from release")
    rows = read_table(STUDY / "HiMOHub_step56/figures.tsv")
    expected = {
        f"{stem}{number}"
        for stem, count in (("Fig", 8), ("EDFig", 10), ("SupFig", 35))
        for number in range(1, count + 1)
    }
    require(paths(rows, "key") == expected, "Incomplete figure index")
    for row in rows:
        for name in row["sources"].split(" | "):
            require(
                (STUDY / name).resolve().relative_to(ROOT).as_posix() in names,
                f"Missing source for {row['key']}: {name}",
            )
    print(f"Verified {len(rows)} figure entries and their source paths.")


def verify_web(names):
    included = {name.removeprefix("web/") for name in names if name.startswith("web/HiMOHub_step")}
    require(
        paths(read_table(WEB / "source.tsv"), "path") == included, "Web source manifest differs"
    )
    routes = read_table(WEB / "frontend.tsv")
    paths(routes, "route")
    generated = [row for row in routes if row["kind"] == "workspace-data"]
    require(len(generated) == 11, "Unexpected workspace resource count")
    for row in routes:
        if row["kind"] != "workspace-data":
            require(row["path"] in included, f"Missing browser source for {row['route']}")
    print(f"Verified {len(included)} portal source files and {len(routes)} browser resources.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compile", action="store_true", help="Also parse Python sources in memory"
    )
    args = parser.parse_args()
    names = checksums(ROOT)
    print(f"Verified {len(names)} file hashes.")
    verify_study(names)
    verify_web(names)
    if args.compile:
        sources = sorted(name for name in names if name.endswith(".py"))
        for name in sources:
            compile((ROOT / name).read_bytes(), name, "exec")
        print(f"Compiled {len(sources)} Python sources.")


if __name__ == "__main__":
    main()
