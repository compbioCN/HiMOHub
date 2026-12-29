"""Local HiMOHub query mapping. No network, atlas server or expression database is used."""
import argparse
import csv
import json
import os
from pathlib import Path
import platform
import sys

# Small matrix products run faster with one BLAS thread. Respect user settings.
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(key, "1")

from formats51 import read_query
from engine51 import analyze
import numpy as np
import h5py
import scipy

VERSION = "1.0"
FIELDS = {
    "cells": ("id", "type", "subtype", "cluster", "status", "similarity", "gap", "subtypeGap",
              "x", "y", "detected", "markers", "disease", "diseaseScore"),
    "types": ("type", "n", "color"),
    "programs": ("name", "theme", "matched", "total", "available", "scored", "mean"),
    "diseases": ("type", "code", "disease", "similarity", "n", "programs", "profiles",
                 "donors", "studies", "sources", "studyIds"),
}


def tsv(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def json_file(path, value):
    with path.open("x", encoding="utf-8") as f:
        json.dump(value, f, ensure_ascii=False, allow_nan=False, indent=2)
        f.write("\n")


def save(report, target, with_json):
    target.mkdir(mode=0o700, parents=True, exist_ok=False)
    for key, fields in FIELDS.items():
        records = report[key]
        tsv(target/(key+".tsv"), fields,
            (["|".join(map(str, item[k])) if k=="studyIds" else item[k] for k in fields]
             for item in records))
    tsv(target/"scores.tsv", ["id"]+[p["name"] for p in report["programs"]],
        ([row["id"]]+scores for row,scores in zip(report["cells"],report["scores"],strict=True)))
    if with_json:
        json_file(target/"report.json",report)
    # The summary is written last so incomplete runs can be identified.
    json_file(target/"summary.json",report["meta"])


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Map human single-cell or single-nucleus RNA expression with the frozen HiMOHub atlas.",
        epilog="Supply de-identified data from a trusted source. Case similarities are for research only.")
    parser.add_argument("input",type=Path,help="H5AD, h5Seurat, 10x H5 or a ZIP of 10x MTX counts")
    parser.add_argument("--out",type=Path,required=True,help="New output directory")
    parser.add_argument("--json",action="store_true",help="Also write the complete machine-readable report")
    parser.add_argument("--version",action="version",version="HiMOHub Reference Mapping "+VERSION)
    args = parser.parse_args(argv)
    if args.out.exists() or args.out.is_symlink():
        parser.error("Select a new output directory. Existing results are preserved.")
    if args.input.is_symlink() or not args.input.is_file():
        parser.error("Choose a local regular file with a supported extension.")
    try:
        query = read_query(args.input)
        report = analyze(query.X,query.genes,query.cells,scale=query.scale)
        meta = report["meta"]
        meta.update(format=query.format,source=query.source,softwareVersion=VERSION,
                    software=dict(python=platform.python_version(),numpy=np.__version__,
                                  scipy=scipy.__version__,h5py=h5py.__version__))
        save(report,args.out,args.json)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    print(f"{meta['cells']:,} profiles, {meta['shared']:,} shared markers, "
          f"{meta['mapped']:,} projected, {meta['confident']:,} without ambiguity flags.")
    print(f"{meta['programs']} programs scored. {len(report['diseases'])} class–disease comparisons.")
    if meta["mapped"]==0:
        print("No cells qualified for projection. Check human gene symbols and marker detection.", file=sys.stderr)
    print("Case-reference similarity describes expression patterns only. It cannot establish a diagnosis.")


if __name__=="__main__":
    main()
