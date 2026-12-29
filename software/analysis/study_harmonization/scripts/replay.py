"""Rebuild the atlas from fitted tables in a fresh temporary directory, compare exported values."""

from base import *
import tempfile, shutil, subprocess


def digest(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


status = {}
env = dict(
    os.environ,
    HIMO_SOURCE_REGISTRY=str(T.parent),
    HIMO_STUDY_ATLAS=str(A),
    HIMO_SHARED_CONTROLS=str(B),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
)
with tempfile.TemporaryDirectory(prefix="himo_replay_") as tmp:
    dest = Path(tmp)
    env["SC_CACHE"] = tmp
    for folder in ["scripts", "fine", "geo", "extra", "multi", "bulk", "methyl", "genetics", "ibd"]:
        shutil.copytree(ROOT / folder, dest / folder, ignore=shutil.ignore_patterns("__pycache__"))
    for folder in ["analysis", "inventory", "logs", "report"]:
        (dest / folder).mkdir()
    shutil.copyfile("inventory/h5review.tsv", dest / "inventory/h5review.tsv")
    for name in ["programs", "transfer", "add", "combine", "extend", "release", "check_agent"]:
        print(name, flush=True)
        out = subprocess.run(
            [sys.executable, "scripts/launch.py", sys.executable, "-u", "scripts/" + name + ".py"],
            capture_output=True,
            cwd=dest,
            env=env,
        )
        if out.returncode:
            raise RuntimeError((name, out.stdout[-400:], out.stderr[-900:]))
        status[name] = "PASS"
    checks = {}
    for f in (
        sorted((dest / "analysis").glob("*"))
        + sorted((dest / "inventory").glob("*"))
        + [dest / "logs" / n for n in ("combined.json", "tables.json", "agent.json")]
    ):
        n = f.relative_to(dest)
        assert digest(f) == digest(ROOT / n), n
        checks[str(n)] = digest(f)
    assert len(checks) >= 15
    status["identical_exports"] = checks
    Path("logs/replay.json").write_text(json.dumps(status, indent=2))
    print("verified", len(checks))
