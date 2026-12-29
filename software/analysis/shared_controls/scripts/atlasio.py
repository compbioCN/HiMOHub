import csv, gzip, os, json, sys, hashlib, sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)


def phase(env, local):
    p = Path(os.environ.get(env, ROOT.parent / local))
    return p


P1 = phase("HIMO_SOURCE_REGISTRY", "source_registry")
P3 = phase("HIMO_STUDY_ATLAS", "study_atlas")


def rows(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def save(p, data):
    it = iter(data)
    row = next(it)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as f:
        w = csv.DictWriter(
            f,
            list(row),
            delimiter="\t",
            lineterminator="\n",
            quoting=csv.QUOTE_NONE,
            quotechar=None,
        )
        w.writeheader()
        w.writerow(row)
        w.writerows(it)


def js(p, r):
    Path(p).write_text(json.dumps(r, indent=2, ensure_ascii=False) + "\n")
    print(r)


def role(j):
    if j in ("CD_paired", "AD_paired"):
        return "paired"
    if j in ("MYO_subtype", "CD_activity"):
        return "within_disease"
    if j in ("ADem_cortex", "Park_cortex", "MS_white"):
        return "neuro"
    if j in (
        "Emp_immune",
        "Emp_nonimmune",
        "CD_LP",
        "CD_EP",
        "CD_stroma",
        "AD_skin_T",
        "RA_Tscm",
        "CD_monocytes",
        "UC_monocytes",
    ):
        return "fraction"
    if j.endswith("_mixed"):
        return "mixed_only"
    if j == "Pulp":
        return "descriptive"
    return "exploratory"


def studies():
    return [
        r["job"] for src in ("scripts/cohorts.tsv", "geo/analysis/summary.tsv") for r in rows(src)
    ]
