from pathlib import Path
import sys
import numpy as np
import pandas as pd
import scipy.stats as ss

folder = Path(__file__).resolve().parent
rootdir = folder.parents[1]
pilot = rootdir / "HiMOHub_step9_design"
out = folder / "derived"
out.mkdir(exist_ok=True)
sys.path.insert(0, str(pilot))


def save(d, label):
    d.to_csv(out / (label + ".tsv"), sep="\t", index=False, float_format="%.11g")


def load(file):
    return pd.read_csv(file, sep="\t")


def get(label):
    return load(out / (label + ".tsv"))
