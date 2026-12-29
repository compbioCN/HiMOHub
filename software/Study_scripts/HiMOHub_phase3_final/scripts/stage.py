import csv, concurrent.futures, sys
from sources import *

cfg = {}
for a in ["HiMOHub_phase3", "HiMOHub_phase3b"]:
    for r in csv.DictReader(open(ROOT.parent / a / "scripts/cohorts.tsv"), delimiter="\t"):
        if r["job"] not in [
            "ADem_cortex",
            "Park_cortex",
            "ASCVD_cortex",
            "MS_B",
            "Pulp",
            "MASH_liver",
            "MS_white",
        ]:
            cfg[r["tag"]] = 1


def fetch(t):
    try:
        if t in ["94c01a", "5f1c37"]:
            r = next(
                x
                for x in csv.DictReader(open(P1 / "tables/manifest.tsv"), delimiter="\t")
                if x["file_id"].startswith(t)
            )
            b = cache / (t + ".h5ad")
            if not b.exists():
                h = hashlib.sha256()
                with open(r["path"], "rb") as f, b.with_suffix(".tmp").open("xb") as g:
                    while x := f.read(8388608):
                        h.update(x)
                        g.write(x)
                assert b.with_suffix(".tmp").stat().st_size == int(r["expected_bytes"])
                b.with_suffix(".sha").write_text(h.hexdigest())
                b.with_suffix(".tmp").rename(b)
            print(t, b.stat().st_size, flush=True)
        else:
            stage(t)
    except Exception as e:
        print("FAILED", t, repr(e), flush=True)
        raise


with concurrent.futures.ThreadPoolExecutor(3) as pool:
    list(pool.map(fetch, sys.argv[1:] or ["94c01a", "5f1c37"] + list(cfg)))
