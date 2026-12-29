"""Stage verified H5AD source copies before updating the project labels. Originals remain read-only."""

from pathlib import Path
import os, sys, shutil, time, json
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / "HiMOHub_step30/sc30"
os.umask(0o077)
if not __debug__:
    raise RuntimeError("Export assertions are required. Run Python without optimisation.")


def copy(i):
    f = BASE / "h5ad" / f"{i}.h5ad"
    check = BASE / "h5ad" / f"{i}.ready"
    assert (
        f.stat().st_size == int(check.read_text())
        and check.stat().st_mtime_ns >= f.stat().st_mtime_ns
    )
    out = HERE / "h5ad" / f"{i}.h5ad"
    if out.exists():
        assert out.stat().st_size == f.stat().st_size or (HERE / "h5ad" / f"{i}.ready").is_file()
        return out.stat().st_size
    tmp = out.with_suffix(".temp")
    shutil.copyfile(f, tmp)
    assert tmp.stat().st_size == f.stat().st_size
    tmp.replace(out)
    return out.stat().st_size


if __name__ == "__main__":
    assert shutil.disk_usage(HERE).free > 550 * 1024**3
    t = time.monotonic()
    n = 0
    tasks = sorted(range(260), key=lambda i: (BASE / "h5ad" / f"{i}.h5ad").stat().st_size)
    with ThreadPoolExecutor(4) as pool:
        for i, b in enumerate(pool.map(copy, tasks), 1):
            n += b
            if i % 10 == 0:
                print("H5AD", i, n, round(time.monotonic() - t, 2), flush=True)
