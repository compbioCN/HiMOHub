"""Compare re-estimated results to the delivered version."""

from atlasio import *
from openpyxl import load_workbook

dest = Path(sys.argv[1]).resolve()
assert dest != ROOT and (dest / "HiMOHub_atlas.sqlite").is_file()


def files(base):
    return {
        p.relative_to(base)
        for g in (
            "analysis/*.tsv",
            "analysis/*/main_*",
            "logs/analysis_audit.json",
            "logs/db.json",
            "logs/api_tests.json",
            "logs/sc_summary.json",
            "HiMOHub_atlas.sqlite",
            "report/*.png",
        )
        for p in base.glob(g)
    }


def sha(p):
    with gzip.open(p, "rb") if p.suffix == ".gz" else p.open("rb") as f:
        h = hashlib.sha256()
        while b := f.read(1024 * 1024):
            h.update(b)
    return h.digest()


a = files(ROOT)
b = files(dest)
assert a == b and len(a) > 75, a ^ b
err = [str(f) for f in sorted(a) if sha(ROOT / f) != sha(dest / f)]


def sheet_hash(base):
    (f,) = (base / "report").glob("*.xlsx")
    wb = load_workbook(f, read_only=True, data_only=True)
    h = hashlib.sha256()
    for sheet in wb:
        h.update(sheet.title.encode())
        for row in sheet.values:
            h.update(str(row).encode())
    return h.hexdigest()


if sheet_hash(ROOT) != sheet_hash(dest):
    err.append("workbook values")
print(
    json.dumps(
        dict(
            status="PASS" if not err else "FAIL",
            total=len(a),
            input="stored counts and annotations, previously audited bulk and multi tables",
            scope="analysis summary and model tables, 4 audits, SQLite, both PNGs. Gzip compared decompressed. Workbook values separately.",
            differences=err,
        ),
        indent=2,
    )
)
assert not err, err
