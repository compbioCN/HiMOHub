"""Reconstruct only the frozen unit roster. No network requests or re-extraction outside this directory."""

from cells import *
from denseplus import test
from mtx import dorun
from mtarch import arun


def call(*args):
    subprocess.run(list(map(str, args)), check=True)


def py(script, *args):
    call(sys.executable, script, *args)


def build():
    freeze = list(rows("units.tsv"))
    ids = sorted(set(v["file_id"] for v in freeze))
    observed = set(f.parent.name for f in units.glob("*/READY"))
    targets = set(x["unit_id"] for x in freeze)
    if observed == targets:
        py("verify_freeze.py")
        return
    if observed - targets:
        raise ValueError("Output already contains units from another roster")
    wanted = set(x["file_id"] for x in freeze if x["unit_id"] not in observed)
    cache.mkdir(exist_ok=True)
    call("g++", "-std=c++17", "-O3", "sparse.cpp", "-o", cache / "sparser")
    call("g++", "-O3", "mtx.cpp", "-o", cache / "mtx", "-lz")
    needed = set(wanted)
    for k in wanted:
        if files[k]["format"] == "mtx":
            b, g = files[k]["barcode_file"], files[k]["gene_file"]
            if b and g:
                needed.update([b, g])
            else:
                needed.update(
                    t
                    for t in profiles[project(k)]
                    if files[t]["name"].split("_")[0] == files[k]["name"].split("_")[0]
                )
    needed.update(k for k in profiles["GEO/GSE324954"] if "meta_scrna" in files[k]["name"])
    with cf.ThreadPoolExecutor(4) as e:
        list(e.map(get, sorted(needed)))
    assert all(loc(k).exists() for k in needed)
    rd = [k for k in wanted if files[k]["name"].lower().endswith((".rds", ".rds.gz"))]
    if rd:
        call("Rscript", "--vanilla", "readdata.R", *rd)
        if any("GSE324954" in files[k]["name"] for k in rd):
            a = next(str(loc(k)) for k in rd if "GSE324954" in files[k]["name"])
            b = next(str(loc(k)) for k in needed if "GSE324954_meta_scrna" in files[k]["name"])
            call(
                "Rscript",
                "--vanilla",
                "-e",
                'z=commandArgs(TRUE);m=readRDS(z[2]);stopifnot(identical(rownames(m),readLines(paste0(z[1],".bc"))));write.table(m,paste0(z[1],".md"),sep="\\t",quote=FALSE,row.names=FALSE)',
                a,
                b,
            )
        py("postR.py")
    if any(project(k) == "GEO/GSE210395" for k in wanted):
        py("long.py")
    if any(project(k) == "GEO/GSE169136" or files[k]["format"] == "text" for k in wanted):
        py("supplementary.py")
    for k in wanted:
        f = files[k]
        p = project(k)
        if p in ["GEO/GSE210395", "GEO/GSE169136"] or k in rd or f["format"] == "text":
            continue
        if f["format"] == "mtx":
            if p == "GEO/GSE137029":
                with open(str(loc(k)) + ".shape", "wb") as h:
                    subprocess.run(
                        [str(cache / "mtx"), str(loc(k)), str(loc(k)) + ".mtx"],
                        stdout=h,
                        check=True,
                    )
            dorun(k)
        elif f["format"] in ["archive", "gzip+tar"]:
            arun(k)
        elif f["format"] in ["text_or_table", "gzip+text"]:
            test(k)
        else:
            raise ValueError(f["name"])
    py("enrich.py")
    if any(project(k) == "GEO/GSE180759" for k in wanted):
        py("fixmeta.py")
    if any(project(k) == "GEO/GSE137029" for k in wanted):
        for k in profiles["GEO/GSE137029"]:
            if "barcodes" in files[k]["name"]:
                get(k)
        py("pair.py")
    py("verify_freeze.py")


if __name__ == "__main__":
    build()
