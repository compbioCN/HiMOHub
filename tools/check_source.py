"""Verify a HiMOHub checkout, its figure provenance and the portal source map."""

import argparse
import csv
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT / "software/analysis"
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


def checksums(root, manifest="SHA256SUMS"):
    names = set()
    for row in (root / manifest).read_text(encoding="utf-8").splitlines():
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


def verify_layout(names):
    """Check paths and text together so moving a directory cannot leave stale links."""
    obsolete = re.compile(rb"(?:HiMOHub_)?(?:steps?|phases?)[_. -]?[0-9]", re.I)
    for name in sorted(names):
        path = ROOT / name
        require(not obsolete.search(name.encode()), f"Numbered work directory in {name}")
        if path.suffix in {".md", ".py", ".sh", ".R", ".tsv", ".js", ".html", ".css", ".json"}:
            require(not obsolete.search(path.read_bytes()), f"Old workspace reference in {name}")
    print("Verified task names in source paths and references.")


def verify_study(names):
    prefix = "software/analysis/"
    included = {name.removeprefix(prefix) for name in names if name.startswith(prefix)}
    require(checksums(STUDY) | {"SHA256SUMS"} == included, "Study manifest differs from release")
    rows = read_table(STUDY / "publication_figures/figures.tsv")
    expected = {
        f"{stem}{number}"
        for stem, count in (("Fig", 7), ("EDFig", 10), ("SupFig", 35))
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
    included = {
        name.removeprefix("web/") for name in names
        if name.startswith("web/") and name.count("/") >= 2 and not name.startswith("web/demo/")
    }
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
    verify_layout(names)
    for manifest in sorted((ROOT / "software").glob("*/SHA256SUMS*")):
        if manifest.parent != STUDY:
            checksums(manifest.parent, manifest.name)
    verify_study(names)
    verify_web(names)
    if args.compile:
        sources = sorted(name for name in names if name.endswith(".py"))
        for name in sources:
            compile((ROOT / name).read_bytes(), name, "exec")
        print(f"Compiled {len(sources)} Python sources.")


if __name__ == "__main__":
    main()
