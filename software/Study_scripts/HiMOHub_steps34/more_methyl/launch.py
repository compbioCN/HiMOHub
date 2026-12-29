from lib import *
import subprocess
from concurrent.futures import ThreadPoolExecutor

Path("models").mkdir(exist_ok=True)
Path("logs").mkdir(exist_ok=True)
design = list(read("design.tsv"))
src = list(read("inputs.tsv"))


def run(i):
    p = Path("models/" + str(i) + ".summary")
    if (
        p.exists()
        and "--all" not in sys.argv
        and {r["contrast"] for r in read(str(p))}
        == {r["contrast"] for r in design if r["file_id"] == src[i - 1]["file_id"]}
    ):
        return True
    with open("logs/" + str(i) + ".log", "w") as log:
        e = subprocess.run(["Rscript", "run.R", str(i)], stdout=log, stderr=subprocess.STDOUT)
    print("task", i, e.returncode, flush=True)
    return e.returncode == 0


with ThreadPoolExecutor(int(os.environ.get("METH_NCPU", "5"))) as ex:
    assert all(list(ex.map(run, range(int(os.environ.get("METH_FIRST", "1")), len(src) + 1))))
