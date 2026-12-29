from agg import *
import subprocess


def fit(p):
    a = sp.load_npz(p / "counts.npz")
    a.toarray().astype("<i4").tofile(cache / (p.name + ".bin"))
    if "--skip-previous" in sys.argv and (p / "main_tests.tsv").exists():
        return True
    cp = subprocess.run(
        ["Rscript", "--vanilla", "scripts/02_fit.R", p.name], capture_output=True, text=True
    )
    print(cp.stdout, cp.stderr, flush=True)
    if cp.returncode:
        print("ERROR", p.name, flush=True)
        return False
    return True


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        assert all(list(pool.map(fit, sorted(p.parent for p in out.glob("*/summary.tsv")))))
