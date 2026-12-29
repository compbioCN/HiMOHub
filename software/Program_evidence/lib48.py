from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import sys, csv, json, os
import numpy as np

W = Path(__file__).resolve().parent
R = W.parent
F = R / "matrix_workspace"
E = F / "extra47/release"
D = R / "study_models"
A = W / "audit"


def read(f):
    return json.loads(Path(f).read_text())


def table(f):
    with Path(f).open() as g:
        return list(csv.DictReader(g, delimiter="\t"))


def save(f, rows):
    rows = list(rows)
    if not rows:
        return
    with open(f, "w") as g:
        w = csv.DictWriter(g, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(f, d):
    Path(f).write_text(json.dumps(d, ensure_ascii=False, indent=2, allow_nan=False))


def server():
    """Load the same server as the donor contrast builder in a prepared runtime."""
    runtime = (
        Path(os.environ.get("HIMOHUB_WEB_RUNTIME") or R.parent / "web").expanduser().resolve()
    )
    entry = runtime / "backend/portal31"
    if (
        not (entry / "server31.py").is_file()
        or not (runtime / "source_registry/tables/studies.tsv").is_file()
    ):
        raise FileNotFoundError("Set HIMOHUB_WEB_RUNTIME to the prepared portal runtime.")
    sys.path.insert(0, str(entry))
    import server31

    return server31
