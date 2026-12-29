"""Secondary subset with sample-code ordinal 001 in both groups, no new participants."""

from summarize import *
import subprocess, tempfile, shutil

(q,) = tsv(out / "summary.tsv")
folder = here / "ordinal001"
folder.mkdir(exist_ok=True)
a = tsv(here / "label_audit.tsv")
ids = {r["donor"] for r in a if r["selected"] == "1" and r["code_order"] in ["Ja001E", "Ha001E"]}
assert len(ids) == 23
name = "COMBAT_Sepsis_001"
with tempfile.TemporaryDirectory(dir=cache) as td:
    t = Path(td)
    dest = t / "analysis" / name
    dest.mkdir(parents=True)
    shutil.copytree(here / "scripts", t / "scripts")
    src = out / q["job"]
    for f in ["qc", "pseudobulk", "cell_types"]:
        tab(dest / (f + ".tsv"), [z for z in tsv(src / (f + ".tsv")) if z["donor"] in ids])
    shutil.copyfile(src / "features.tsv.gz", dest / "features.tsv.gz")
    data = [z["donor"] in ids for z in tsv(src / "pseudobulk.tsv")]
    A = sp.load_npz(src / "counts.npz")[data]
    A.toarray().astype("<i4").tofile(t / (name + ".bin"))
    tab(dest / "summary.tsv", [dict(job=name, adjust="age+sex")])
    tab(t / "analysis/summary.tsv", [dict(job=name)])

    def do(s, *args):
        subprocess.run(
            ["Rscript", "--vanilla", "scripts/" + s, *args],
            cwd=t,
            env={**os.environ, "SC_CACHE": str(t)},
            check=True,
        )

    do("02_fit.R", name)
    shutil.copyfile(dest / "main_tests.tsv", t / "analysis/tests.tsv")
    do("04_state.R")
    for k in ("main_tests.tsv", "main_evidence.tsv.gz", "main_composition.tsv"):
        shutil.copyfile(dest / k, folder / k)
    shutil.copyfile(t / "analysis/state.tsv", folder / "state.tsv")
    tab(folder / "donors.tsv", tsv(dest / "qc.tsv"))
x = tsv(src / "main_evidence.tsv.gz")
y = {(r["lineage"], r["feature"]): r for r in tsv(folder / "main_evidence.tsv.gz")}
res = []
for typ in sorted(set(z["lineage"] for z in x)):
    both = [
        (z, y[typ, z["feature"]]) for z in x if z["lineage"] == typ and (typ, z["feature"]) in y
    ]
    sig = [(z, w) for z, w in both if float(z["fdr"]) < 0.05]
    concord = lambda pair: float(pair[0]["effect"]) * float(pair[1]["effect"]) > 0
    res.append(
        dict(
            lineage=typ,
            common=len(both),
            all_donors_bh05=len(sig),
            same_direction=sum(map(concord, sig)),
            both_bh05_concordant=sum(concord(u) and float(u[1]["fdr"]) < 0.05 for u in sig),
        )
    )
tab(folder / "consistency.tsv", res)
print(res)
