from summarize import *
import sys, hashlib

ref = Path(sys.argv[1]).resolve()


def digest(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


n = 0
for folder in ("analysis", "descriptive"):
    for p in sorted((ref / folder).rglob("*")):
        if not p.is_file():
            continue
        other = here / p.relative_to(ref)
        if p.suffix == ".npz":
            a = sp.load_npz(p)
            b = sp.load_npz(other)
            assert a.shape == b.shape and (a != b).nnz == 0, p
        else:
            assert digest(p) == digest(other), p
        n += 1
for f in [
    "design_sources.tsv",
    "geo_projects.tsv",
    "matrix_review.tsv",
    "MS_feature_audit.tsv",
    "review.json",
]:
    assert digest(ref / f) == digest(here / f), f
    n += 1
print("All matched", n)
