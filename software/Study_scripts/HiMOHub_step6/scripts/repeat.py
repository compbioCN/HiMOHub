"""Repeat discovery and transfer in a sibling private scratch directory, verify tabular content."""

from base import *
import shutil, subprocess, tempfile

os.environ.update(
    PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1"
)


def digest(f):
    with (gzip.open if f.suffix == ".gz" else open)(f, "rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


with tempfile.TemporaryDirectory(dir=here.parent, prefix=".himo6-repeat-") as name:
    root = Path(name)
    for sub in ("scripts", "reference", "epithelium"):
        shutil.copytree(here / sub, root / sub)
    (root / "atlas").mkdir()
    for s in [
        "base",
        "discover",
        "disjoint",
        "transfer",
        "coordination",
        "robust",
        "continuum",
        "ileum",
    ]:
        print("verify", s, flush=True)
        subprocess.run(
            [sys.executable, "scripts/launch.py", sys.executable, "scripts/" + s + ".py"],
            cwd=root,
            check=True,
            stdout=subprocess.DEVNULL,
        )
    result = []
    for f in sorted(atlas.glob("*.tsv*")):
        out = root / "atlas" / f.name
        orig = digest(f)
        d = digest(out)
        assert orig == d, f
        result.append(dict(table_name=f.name, content_sha256=orig, replicate_sha256=d))
    save("report/recomputed.tsv", result)
    print(len(result), "tables PASS")
