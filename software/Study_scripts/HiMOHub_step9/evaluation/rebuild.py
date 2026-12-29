"""Stage the validated Step 5 membership, then rebuild full gene matrices for 274 reference contrasts."""

from pathlib import Path
import os, subprocess, shutil, hashlib, csv, sys, concurrent.futures as cf, json
import pandas as pd

p = Path(__file__).resolve().parent
q = p.parents[1]
archive = q / "HiMOHub_step5"
w = p / "bulk"
w.mkdir(exist_ok=True)
os.chdir(w)
os.environ.update(
    S5=str(w),
    HIMO_34=str(q / "HiMOHub_steps34"),
    **{
        "HIMO_PHASE" + tag.upper(): str(q / ("HiMOHub_phase" + tag))
        for tag in ["1", "2", "3", "3b", "3_final"]
    },
)
for d in ["expr", "scripts", "atlas", "logs", "sources"]:
    Path(d).mkdir(exist_ok=True)
for fn in ["shared.py", "plan.py", "units.py", "donors.py", "programs.tsv", "common5.py"]:
    shutil.copyfile(archive / "scripts" / fn, Path("scripts") / fn)


def call(args, label):
    with open("logs/" + label + ".log", "wt") as f:
        subprocess.run(args, stdout=f, stderr=subprocess.STDOUT, check=True)


for job in ["plan", "units", "donors"]:
    call([sys.executable, "-B", "scripts/" + job + ".py"], job)


def read(f):
    return pd.read_csv(
        archive / ("atlas/" + f + ".tsv"), sep="\t", dtype=str, keep_default_na=False
    )


contr = read("contrasts").query("design=='case_ref' and compartment!='unpooled'")
a = (
    read("plan")
    .merge(contr[["idx"]], on="idx")
    .merge(read("staged")[["file_id", "source"]], on="file_id")
)
assert len(a) == 263
a.to_csv("source.tsv", sep="\t", index=False)
contr.to_csv("contexts.tsv", sep="\t", index=False)


def stage(info):
    src = Path(info.source)
    target = Path("sources") / info.file_id
    if not target.exists():
        shutil.copyfile(src, target)
    assert hashlib.file_digest(target.open("rb"), "sha256").hexdigest() == info.sha256


with cf.ThreadPoolExecutor(6) as ex:
    list(ex.map(stage, a.drop_duplicates("file_id").itertuples()))
print("Staging done", flush=True)
# The all-gene variants are included as source files alongside this driver.
# Keeping them explicit avoids rewriting the Step 5 readers at runtime.
call([sys.executable, "-B", "scripts/legacy.py"], "legacy")


def full(i):
    call(["Rscript", "--vanilla", "scripts/full.R", str(i), "12"], "full" + str(i))


with cf.ThreadPoolExecutor(13) as ex:
    list(ex.map(full, ["phase2"] + list(range(12))))
bad = [a for a in contr.idx if not (Path("expr") / (a + ".f32")).exists()]
print("Missing", bad, flush=True)
assert not bad
