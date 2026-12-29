from pathlib import Path
import sys, shutil, subprocess

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from hlib import *

of = Path(os.environ.get("SYNOVIUM_OUT", "synovium")).resolve()
assert "GSE228953" not in (root.parent / "bulk/design.tsv").read_text()
for n, x in source.items():
    if x["project"] != "GEO/GSE228953":
        continue
    (p,) = [
        r[0]
        for r in rows(
            "select distinct original_path from v_project_files where file_id=?", x["file_id"]
        )
    ]
    if not local(n).exists():
        shutil.copyfile(p, local(n))
    assert hashlib.file_digest(local(n).open("rb"), "sha256").hexdigest() == x["sha256"]
desc = gzip.open(local("GSE228953_series_matrix.txt.gz"), "rt").read()
assert "bulk RNA sequencing was performed" in desc
d = []
for gsm, title, z in geo("GSE228953"):
    match = re.fullmatch(r"Synovia of (RA|PsA) patient (ST[0-9]+)", title)
    assert match and z["tissue"] == "synovia"
    cohort = match[1]
    assert z["disease"] == {"RA": "rheumatoid arthritis", "PsA": "psoriatic arthritis"}[cohort]
    d.append([gsm, "_".join(match.groups()), cohort, z["Sex"]])
write(str(of / "gsm.tsv"), "gsm id group sex", d)
os.environ["HIMOHUB_DISCOVERY_COHORT"] = str(p2)
os.environ["INPUT_SOURCES"] = str(root / "sources.tsv")
subprocess.run(["Rscript", str(root / "synovium/model.R")], cwd=of, check=True)
r = read(of / "evidence.tsv.gz")
assert fields == " ".join(r[0]) and len(set(x["feature"] for x in r)) == len(r)
from scipy.stats import false_discovery_control
import numpy as np

q = false_discovery_control([float(x["p"]) for x in r])
assert np.allclose(q, [float(x["fdr"]) for x in r])

s = read(of / "sensitivity.tsv.gz")
assert [r0["feature"] for r0 in r] == [x["feature"] for x in s]
assert np.allclose([float(x["effect"]) for x in r], [float(x["das28"]) for x in s])
d = read(of / "samples.tsv")
from scipy.stats import spearmanr

out = {
    "n": len(d),
    "tests": len(s),
    "adjustment": "DAS28",
    "q05": {
        t: sum(float(x[t + "_q"]) < 0.05 for x in s)
        for t in ("unadjusted", "das28", "das28_sex", "rlog")
    },
    "das28_median": {
        a: float(np.median([float(x["DAS28"]) for x in d if x["Cohort"] == a]))
        for a in ("RA", "PsA")
    },
    "unadjusted_rlog_effect_spearman": float(
        spearmanr([float(x["unadjusted"]) for x in s], [float(x["rlog"]) for x in s]).statistic
    ),
}
(of / "audit.json").write_text(json.dumps(out, indent=2) + "\n")
