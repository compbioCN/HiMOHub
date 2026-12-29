"""Compare an existing fit with a fresh run of run.sh --from-counts."""

from pathlib import Path
import gzip, hashlib, json, sys

base = Path(__file__).resolve().parents[1]
other = Path(sys.argv[1]).resolve()
if other == base:
    raise ValueError("Please supply the independently rebuilt directory")


def digest(p):
    opener = gzip.open if p.suffix == ".gz" else open
    h = hashlib.sha256()
    with opener(p, "rb") as s:
        while part := s.read(1048576):
            h.update(part)
    return h.hexdigest()


def outputs(root):
    pats = (
        "analysis/*.tsv",
        "analysis/*/*_evidence.tsv.gz",
        "analysis/*/*_composition.tsv",
        "analysis/*/*_tests.tsv",
    )
    return {p.relative_to(root) for pattern in pats for p in root.glob(pattern)}


a, b = outputs(base), outputs(other)
if a != b or not a:
    raise ValueError(sorted(map(str, a ^ b)))
files = sorted(a)
files.extend(
    Path("logs", f)
    for f in ("sc_summary.json", "db_audit.json", "query_checks.json", "independent_sc.json")
)
files.extend([Path("HiMOHub_atlas.sqlite"), Path("report/HiMOHub_phase3_atlas.png")])
err = [str(p) for p in files if digest(base / p) != digest(other / p)]
print(
    json.dumps(
        dict(
            input="saved donor-by-lineage count matrices and metadata",
            comparison="sha256 of uncompressed results or audit summaries",
            result_files=len(a),
            checks=4,
            snapshot_files=["HiMOHub_atlas.sqlite", "report/HiMOHub_phase3_atlas.png"],
            differences=err,
            status="PASS" if not err else "FAIL",
        ),
        indent=2,
    )
)
if err:
    sys.exit(1)
