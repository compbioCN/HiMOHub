import ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
import os

os.environ["NUMPY_MADVISE_HUGEPAGE"] = "0"
from sources import *
import csv, subprocess, time
from scipy.sparse import load_npz
import prepA, prepB

os.chdir(ROOT)


def read(p):
    return csv.DictReader(open(p), delimiter="\t")


def run(r):
    job = r["job"]
    p = ROOT / "analysis" / job
    if not (p / "summary.tsv").exists():
        if r["tag"] == "842124":
            raise RuntimeError("run lung.py first")
        m = prepA if r["batch"] == "3" else prepB
        lin = m.lineage
        m.lineage = (
            lambda t: lin(t) + "|" + t
            if lin(t) in ("MonoMac", "Fibroblast", "Epithelial", "T")
            else "Other"
        )
        m.run({k: v for k, v in r.items() if k != "batch"})
    ref = (
        Path(
            os.environ.get(
                "HIMO_PHASE" + r["batch"].upper(),
                ROOT.parent.parent / ("HiMOHub_phase" + r["batch"]),
            )
        )
        / "analysis"
        / job
    )
    for name in ["cell_types", "qc"]:

        def f(q):
            return sorted(
                (i["donor"], i["arm"], i.get("cell_type", ""), int(i["kept"]))
                for i in read(q / (name + ".tsv"))
            )

        assert f(ref) == f(p), job
    assert (
        next(read(ref / "summary.tsv"))["total_umi"] == next(read(p / "summary.tsv"))["total_umi"]
    )
    if not (cache / (job + ".bin")).exists():
        load_npz(p / "counts.npz").toarray().astype("<i4").tofile(cache / (job + ".bin"))
    if not (p / "main_tests.tsv").exists():
        subprocess.run(["Rscript", "scripts/fit.R", job], check=True)


if __name__ == "__main__":
    cfg = {}
    for b in ["3", "3b"]:
        for r in read(
            Path(
                os.environ.get("HIMO_PHASE" + b.upper(), ROOT.parent.parent / ("HiMOHub_phase" + b))
            )
            / "analysis/summary.tsv"
        ):
            if r["job"] not in [
                "ADem_cortex",
                "Park_cortex",
                "ASCVD_cortex",
                "MS_B",
                "Pulp",
                "MASH_liver",
            ] and (r["source"].startswith("CELLxGENE/") or r["tag"] == "842124"):
                cfg[r["job"]] = dict(
                    batch=b,
                    **{
                        k: r[k]
                        for k in [
                            "job",
                            "tag",
                            "disease_id",
                            "case_label",
                            "tissue",
                            "selection",
                            "adjust",
                        ]
                    },
                )
    if sys.argv[1:]:
        run(cfg[sys.argv[1]])
        sys.exit()
    print("jobs", list(cfg), flush=True)

    def child(j):
        x = subprocess.run([sys.executable, "-u", __file__, j])
        print("EXIT", j, x.returncode, flush=True)
        return x.returncode

    tasks = []
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        while cfg:
            for j, r in list(cfg.items()):
                if (cache / (r["tag"] + ".h5ad")).is_file() or (
                    ROOT / "analysis" / j / "summary.tsv"
                ).exists():
                    tasks.append(pool.submit(child, j))
                    del cfg[j]
            if not cfg:
                break
            if (cache / "endstage").is_file():
                print("UNAVAILABLE", list(cfg), flush=True)
                break
            time.sleep(4)
    assert all(f.result() == 0 for f in tasks)
