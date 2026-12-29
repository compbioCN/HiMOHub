"""Execute selected aggregate analyses in an isolated scratch directory."""
from __future__ import annotations
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TASKS = {
    "benchmark": ("Benchmark29", ["replay.py", "test_checker.py"]),
    "bulk": ("Bulk_module_replay", ["replay.py"]),
    "cross-tissue": ("Cross_tissue_analysis", ["check_results.py"]),
    "shared": ("Shared_responses", ["replay41.py"]),
    "reliability": ("Validation", ["reliability/stats55.py", "reliability/check.py"]),
    "validation": ("Validation", ["validation/replay55.py"]),
}


def run(task: str):
    module, scripts = TASKS[task]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONOPTIMIZE", None)
    print(f"\n[{task}] {module}", flush=True)
    with tempfile.TemporaryDirectory(prefix="himohub-") as temporary:
        root = Path(temporary) / module
        shutil.copytree(ROOT / "software" / module, root,
                        ignore=shutil.ignore_patterns("__pycache__", "raw", "output", "geo", "*.h5ad", "*.h5"))
        for script in scripts:
            subprocess.run([sys.executable, "-B", script], cwd=root, env=env, check=True)
    print(f"[{task}] passed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=["all", *TASKS])
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use normal Python with assertions enabled.")
    for task in TASKS if args.task=="all" else [args.task]:
        run(task)


if __name__ == "__main__":
    main()
