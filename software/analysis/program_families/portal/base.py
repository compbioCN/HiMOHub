from pathlib import Path
import hashlib, json, sqlite3, sys
import numpy as np, pandas as pd

P = Path(__file__).resolve().parent
OLD = P.parents[1] / "program_discovery"
D = OLD / "discovery"
E = OLD / "evaluation"
R = P / "derived"
sys.path.insert(0, str(E))
from hub import Hub


def read(f):
    return pd.read_csv(
        f,
        sep="\t",
        keep_default_na=False,
        dtype={"p": str, "dx": str, "source": str, "disease_id": str, "gene": str},
    )


def write(t, f):
    pd.DataFrame(t).to_csv(R / f, index=False, sep="\t", float_format="%.10g")


def sha(p):
    with open(p, "rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()
