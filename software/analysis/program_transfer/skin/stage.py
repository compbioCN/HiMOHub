from common import *
import shutil, concurrent.futures

D = {x["project"][7:]: x for x in read(s5 / "atlas/plan.tsv") if x["project"][7:] in cohorts}
A = next(x for x in read(p2 / "design/analyses.tsv") if x["job"] == "PSO_lesion")
D["268958"] = dict(
    file_id=A["file_id"],
    filename=A["filename"],
    assay="counts",
    platform="ENSG",
    transform="voom_TMM",
)
S = {x["file_id"]: x for x in read(s5 / "atlas/staged.tsv")}


def one(k):
    r = D[k]
    b = S[r["file_id"]]
    dst = dk / (k + ".gz")
    if not dst.exists():
        shutil.copyfile(b["source"], dst)
    assert sha(dst) == b["sha256"]
    with gzip.open(dst, "rt") as h:
        print(k, h.readline()[:130], flush=True)
    return dict(
        gse=k,
        file_id=r["file_id"],
        filename=r["filename"],
        sha256=b["sha256"],
        assay=r["assay"],
        platform=r["platform"],
    )


with concurrent.futures.ThreadPoolExecutor(5) as pool:
    out = list(pool.map(one, cohorts))
save("inputs.tsv", out)
