"""Materialize the matrix worker's public examples in a prepared portal tree.

Pass a directory containing the portal data folders. Input checksums pin the
browser reference and eight public examples to this release. No submitted files
or results are needed. Network access is optional and always explicit.
"""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
PUBLIC = "https://himohub.sklod.top"
KINDS = (
    "cluster",
    "bulk",
    "counts",
    "protein",
    "beta",
    "metabolite",
    "microbe",
    "other",
)


def read_inputs(root, fetch):
    """Read the public input files, verifying bytes before decoding."""
    inputs = {}
    with (HERE / "workspace_inputs.tsv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            path = root / row["path"]
            if path.is_file():
                data = path.read_bytes()
            elif fetch:
                with urlopen(PUBLIC + row["route"], timeout=60) as response:
                    data = response.read(int(row["bytes"]) + 1)
            else:
                raise FileNotFoundError(
                    f"Missing {path}. Supply the public files or use --download."
                )
            if hashlib.sha256(data).hexdigest() != row["sha256"]:
                raise ValueError(f"Input does not match this release: {path}")
            inputs[path] = data
    return inputs


def materialize(root, fetch=False):
    """Reproduce the worker scripts and the two historical demo aliases."""
    inputs = read_inputs(root, fetch)
    matrix_workspace = root / "matrix_workspace"
    site_templates = root / "site_templates"
    examples = site_templates / "examples"
    reference = inputs[matrix_workspace / "refs" / "reference47.json"]
    outputs = {
        matrix_workspace / "assets" / "refdata47.js": b"globalThis.RefData47=" + reference + b";"
    }
    for kind in KINDS:
        data = {
            "matrix": inputs[examples / f"{kind}.tsv"].decode("utf-8"),
            "meta": ""
            if kind == "cluster"
            else inputs[examples / f"{kind}-groups.tsv"].decode("utf-8"),
        }
        script = ("self.demo47=" + json.dumps(data, ensure_ascii=False) + ";").encode(
            "utf-8"
        )
        outputs[site_templates / "assets" / f"demo50-{kind}.js"] = script + b"\n"
        if kind in ("bulk", "cluster"):
            alias = "atlas47.js" if kind == "cluster" else "expression47.js"
            outputs[matrix_workspace / "assets" / alias] = script

    # Refuse a mismatched tree before creating any new files.
    files = {**inputs, **outputs}
    for path, data in files.items():
        if path.exists() and path.read_bytes() != data:
            raise FileExistsError(f"Existing file differs: {path}")
    for path, data in files.items():
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(data)
    print(
        f"Verified {len(inputs)} inputs. Prepared {len(outputs)} matrix worker resources."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "root", type=Path, help="Portal runtime directory containing the prepared data folders"
    )
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing inputs from the public portal",
    )
    args = parser.parse_args()
    try:
        materialize(args.root.resolve(), args.download)
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))


if __name__ == "__main__":
    main()
