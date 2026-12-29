"""Compare two analysis runs; gzip timestamps and SQLite page layout are immaterial."""

from shared import *

copy = Path(sys.argv[1]).resolve()
assert copy != root and copy.is_dir()


def sha(f):
    if f.name == "staged.tsv":
        a = hashlib.sha256()
        for row in rd(f):
            if not Path(row["source"]).is_absolute():
                row["source"] = str(Path(row["source"]).resolve(strict=True))
            a.update(json.dumps(row, sort_keys=True).encode())
        return a.hexdigest()
    with (gzip.open if f.suffix == ".gz" else open)(f, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def indicator(p):
    x = sha(p)
    y = sha(copy / p)
    return dict(
        file=str(p),
        comparison="resolve_source_path"
        if p.name == "staged.tsv"
        else ("uncompressed" if p.suffix == ".gz" else "bytes"),
        release_sha256=x,
        rerun_sha256=y,
        identical=int(x == y),
    )


files = list(sorted(Path("atlas").glob("*.tsv*"))) + [
    Path("report/inputs.tsv"),
    Path("report/independent_R.tsv"),
]
if len(sys.argv) == 2:
    files.extend(
        Path(x)
        for x in ["report/recompute.tsv", "report/test_cases.tsv", "report/bulk_contrasts.html"]
    )
    z = list(rd(copy / "report/catalog.tsv"))
    d = list(rd("report/catalog.tsv"))
    assert [(x["table_name"], x["file"], x["rows"]) for x in z] == [
        (x["table_name"], x["file"], x["rows"]) for x in d
    ]
    assert all(
        x["sha256"] == y["sha256"] for x, y in zip(z, d) if not x["file"].startswith("atlas/")
    )
rows = [indicator(p) for p in files]
print("files", len(rows), "differences", [r["file"] for r in rows if not r["identical"]])
assert all(x["identical"] for x in rows)
if len(sys.argv) == 2:
    save(copy / "report/replay_check.tsv", rows)
