from pathlib import Path
import sys, os, json

P = Path(__file__).resolve().parent
os.chdir(P)
prev = P.parents[1] / "program_discovery/discovery"
sys.path.append(str(prev))
from common import *

root = src.parent


def df(path):
    return pd.read_csv(
        path,
        sep="\t",
        dtype={"dx": str, "source": str, "diagnosis_code": str, "disease_id": str, "unit": str},
        keep_default_na=False,
    )


def selected():
    x = df(prev / "units.tsv.gz")
    x["age_num"] = pd.to_numeric(x.age_num, errors="coerce")
    return x


def cat(k):
    return np.array(names[k])


names = json.loads((frozen / "categories.json").read_text())
ix = arr("archive_row")
assert np.array_equal(ix, np.load(rel / "analysis_rows.npy")) and len(ix) == 23031807
key = df(src / "report/Atlas_subtypes_named_key.tsv")
units = df(rel / "units.tsv")
measured = sp.load_npz(rel / "measured_genes.npz").tocsr().astype(bool)
measured.eliminate_zeros()


def location(p):
    return (
        "blood"
        if p.endswith("blood")
        else "colon"
        if "rectum" in p
        else "intestine"
        if "ile" in p
        else "cortex"
        if "cortex" in p
        else p.split("_", 1)[1]
    )
