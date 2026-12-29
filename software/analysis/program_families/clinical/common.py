from pathlib import Path
import sys, sqlite3, hashlib
from contextlib import closing
import numpy as np
import pandas as pd
import scipy.stats as ss

base = Path(__file__).resolve().parent
root = base.parents[1]
old = root / "program_discovery/clinical"
out = base / "data"
out.mkdir(exist_ok=True)
sys.path.insert(0, str(old))
from validate import cross, evaluate
from ibdome_pairs import source


def get(key):
    return pd.read_csv(old / "derived" / (key + ".tsv"), sep="\t")


def rd(key):
    return pd.read_csv(out / (key + ".tsv"), sep="\t")


def save(tab, key):
    tab.to_csv(out / (key + ".tsv"), sep="\t", index=False, float_format="%.10g")
