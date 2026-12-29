from shared import *
import subprocess, concurrent.futures


def go(k):
    with open("logs/r_" + str(k) + ".log", "w") as h:
        a = subprocess.run(
            ["Rscript", "--vanilla", "scripts/extract.R", str(k), "9"],
            stdout=h,
            stderr=subprocess.STDOUT,
        )
    return k, a.returncode


with concurrent.futures.ThreadPoolExecutor(10) as pool:
    done = list(pool.map(go, ["discovery_cohort", *range(9)]))
print(done)
expect = [r["idx"] for r in rd("atlas/plan.tsv")] + [
    r["job"] for r in rd(P2 / "design/analyses.tsv")
]
miss = [i for i in expect if not (tmp / "out" / (i + ".tsv")).is_file()]
assert not miss and all(code == 0 for _, code in done), (miss, done)
print(len(expect), "score matrices available")
