"""Rerun the E-MTAB-14039 nucleus model in an isolated analysis folder."""

from pathlib import Path
import csv, sys, gzip, json, hashlib, tempfile, subprocess, os, shutil, ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
os.umask(0o077)
here = Path(__file__).resolve().parent
os.chdir(here)
root = here.parent
extra = root.parent.parent / "HiMOHub_phase3_final" / "extra"
job = "ENDO_snRNAseq_uterus"
old = extra / "analysis" / job
out = here / "analysis" / job
out.mkdir(parents=True, exist_ok=True)
scratch = tempfile.TemporaryDirectory(prefix="himohub_14039_")
cache = Path(scratch.name)
os.environ.update(
    SC_CACHE=str(cache),
    GEOCACHE=str(cache),
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    NUMPY_MADVISE_HUGEPAGE="0",
)
sys.dont_write_bytecode = True
sys.path.insert(0, str(extra))
import uterus, agg
import numpy as np, scipy.sparse as sp
from scipy.stats import false_discovery_control

agg.here = cache


def read(p):
    with (gzip.open if p.suffix == ".gz" else open)(p, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


repairs = {r["file_id"]: r for r in read(root / "checks.tsv") if r["action"] == "verified_deposit"}
assert repairs and len(repairs) <= 2
for k, r in repairs.items():
    p = root / r["name"]
    assert digest(p) == r["new_sha256"]
    (cache / r["name"]).symlink_to(p)
    (cache / (k + ".sha")).write_text(r["new_sha256"])
a = agg.Data("ArrayExpress/E-MTAB-14039", True)
base = read(old / "inputs.tsv")
seen = {r["name"] for r in base}
prev = read(old / "pseudobulk.tsv")
additions = []
for r, s in uterus.sel("snRNAseq"):
    if r["file_id"] not in repairs:
        continue
    assert r["name"] not in seen
    seen.add(r["name"])
    z, f = uterus.reader((r, s))
    d = s["Characteristics[individual]"]
    v = s["Characteristics[disease]"]
    p = s["Characteristics[menstrual_cycle_stage]"]
    b = "snRNAseq" + d
    assert v in ("endometriosis", "normal")
    attrs = {b: dict(label=v, cycle=p, subject=agg.donor(a.pr, d))}
    a.add(
        r["file_id"],
        [uterus.ann("14039", "sdrf")],
        z,
        f,
        [b] * z.shape[0],
        attrs,
        ["All_captured"] * z.shape[0],
        {"All_captured": "All_captured"},
        r["name"],
    )
    additions.append(
        dict(
            library=r["name"],
            donor=agg.donor(a.pr, b),
            subject=agg.donor(a.pr, d),
            label=v,
            cycle=p,
            nuclei=z.shape[0],
            kept=a.lib[-1]["kept"],
            previously_included=agg.donor(a.pr, d) in {x["subject"] for x in prev},
        )
    )
    del z
assert len(additions) == len(repairs)
a.save(
    job, "07.05", "endometriosis", "endometrium", "sensitivity", "cycle", "endometriosis", "normal"
)
inc = cache / "analysis" / job
assert read(old / "features.tsv.gz") == read(inc / "features.tsv.gz")
shutil.copyfile(old / "features.tsv.gz", out / "features.tsv.gz")
inputs = {}
for row in [*base, *read(inc / "inputs.tsv")]:
    assert inputs.setdefault(row["file_id"], row) == row
agg.tab(out / "inputs.tsv", list(inputs.values()))
libs = read(old / "libraries.tsv") + read(inc / "libraries.tsv")
assert len(libs) == len(inputs) - 1 == len(set(r["file_id"] for r in libs))
agg.tab(out / "libraries.tsv", libs)
agg.tab(here / "added_libraries.tsv", additions)
totals = {
    "qc.tsv": "eligible after_doublet low_umi low_genes high_mito kept",
    "pseudobulk.tsv": "cells umi",
    "cell_types.tsv": "before kept",
}
joined = {h: {} for h in totals}
counts = {}
for folder in [old, inc]:
    matrix = sp.load_npz(folder / "counts.npz").astype(np.int64)
    for h, fields in totals.items():
        rows = read(folder / h)
        assert len(rows) == matrix.shape[0] == len({r["donor"] for r in rows})
        for i, row in enumerate(rows):
            k = row["donor"]
            if h == "pseudobulk.tsv":
                assert matrix.getrow(i).sum() == int(row["umi"])
                counts[k] = counts.get(k, 0) + matrix.getrow(i)
            if k not in joined[h]:
                joined[h][k] = row
            else:
                ref = joined[h][k]
                for col in row:
                    if col in fields.split():
                        ref[col] = int(row[col]) + int(ref[col])
                    elif col.startswith("median_"):
                        ref[col] = ""
                    else:
                        assert ref[col] == row[col]
keys = list(counts)
for h in totals:
    assert set(joined[h]) == set(keys)
    agg.tab(out / h, [joined[h][k] for k in keys])
assert len({r["subject"] for r in joined["pseudobulk.tsv"].values()}) == len(keys)
matrix = sp.vstack(list(counts.values()), format="csr")
assert (
    matrix.min() >= 0
    and matrix.max() < 2**31
    and matrix.sum() == sum(int(r["kept_umi"]) for r in libs)
)
sp.save_npz(out / "counts.npz", matrix.astype(np.int32))
matrix.toarray().astype("<i4").tofile(cache / (job + ".bin"))
(summ,) = read(old / "summary.tsv")
(more,) = read(inc / "summary.tsv")
for h in ("source_rows", "primary", "eligible", "after_doublet", "kept", "total_umi"):
    summ[h] = int(summ[h]) + int(more[h])
summ["donors"] = len(keys)
summ["selection"] += " | sensitivity including recovered archive(s)"
agg.tab(out / "summary.tsv", [summ])
assert summ["kept"] == sum(int(x["kept"]) for x in libs)
fit = extra / "scripts/02_fit.R"
subprocess.run(["Rscript", "--vanilla", str(fit), job], check=True)


def check(folder):
    (test,) = read(folder / "main_tests.tsv")
    evidence = read(folder / "main_evidence.tsv.gz")
    assert len(evidence) == int(test["n_test"]) and test["status"] == "ok"
    fdr = false_discovery_control([float(r["p"]) for r in evidence])
    assert np.allclose(fdr, [float(r["fdr"]) for r in evidence], atol=1e-11, rtol=1e-10)
    assert int((fdr < 0.05).sum()) == int(test["n_up"]) + int(test["n_down"])
    return test, {r["feature"]: float(r["effect"]) for r in evidence}


oldtest, be = check(old)
newtest, be2 = check(out)
both = sorted(set(be) & set(be2))
x, y = np.array([(be[k], be2[k]) for k in both]).T
audit = dict(
    analysis="sensitivity_only",
    original=oldtest,
    updated=newtest,
    added=additions,
    common_features=len(both),
    pearson_log2FC=float(np.corrcoef(x, y)[0, 1]),
    median_abs_delta=float(np.median(np.abs(x - y))),
    model_sha256=digest(fit),
    original_counts_sha256=digest(old / "counts.npz"),
    updated_counts_sha256=digest(out / "counts.npz"),
)
(here / "comparison.json").write_text(json.dumps(audit, indent=2) + "\n")
print(json.dumps(audit, indent=2))
scratch.cleanup()
