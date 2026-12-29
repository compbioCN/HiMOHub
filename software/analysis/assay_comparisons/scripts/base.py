from pathlib import Path
import csv, gzip, os, json, sqlite3, hashlib, sys, collections

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)


def src(k):
    inputs = {
        "1": ("HIMO_SOURCE_REGISTRY", "source_registry"),
        "2": ("HIMO_DISCOVERY_COHORT", "discovery_cohort"),
        "3": ("HIMO_STUDY_ATLAS", "study_atlas"),
        "3b": ("HIMO_SHARED_CONTROLS", "shared_controls"),
        "3_final": ("HIMO_STUDY_HARMONIZATION", "study_harmonization"),
    }
    variable, folder = inputs[k]
    return Path(os.environ.get(variable, ROOT.parent / folder))


F = src("3_final")
T = src("1") / "tables"
B = src("3b")
A = src("3")


def rows(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quotechar=None, quoting=csv.QUOTE_NONE)


def write(p, rs, keys=None):
    rs = iter(rs)
    r = next(rs, None)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            keys or list(r),
            delimiter="\t",
            lineterminator="\n",
            quotechar=None,
            quoting=csv.QUOTE_NONE,
        )
        w.writeheader()
        if r:
            w.writerow(r)
            w.writerows(rs)


def db(p=B / "HiMOHub_atlas.sqlite"):
    c = sqlite3.connect(p.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    c.row_factory = sqlite3.Row
    return c


def candidates():
    return [
        r[0]
        for r in db().execute(
            "select symbol from panel union select symbol from v_cross_disease where joint_significant=1 union select gene from saliva_screen where bh20<0.05 order by 1"
        )
    ]
