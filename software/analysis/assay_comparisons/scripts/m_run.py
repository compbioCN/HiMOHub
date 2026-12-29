from base import *
import subprocess, concurrent.futures


def one(i):
    if Path(f"methyl/models/{i}.summary").exists():
        return
    with open(f"logs/m{i}.log", "w") as h:
        a = subprocess.call(
            ["Rscript", "--vanilla", "scripts/ewas.R", str(i)], stdout=h, stderr=subprocess.STDOUT
        )
    print(i, a, flush=True)


q = sorted(
    range(1, 34),
    key=lambda i: -(Path(os.environ["SC_CACHE"]) / list(rows("methyl/inputs.tsv"))[i - 1]["name"])
    .stat()
    .st_size,
)
with concurrent.futures.ThreadPoolExecutor(6) as pool:
    list(pool.map(one, q))
