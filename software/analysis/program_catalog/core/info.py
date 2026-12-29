from pathlib import Path
import pandas as pd, numpy as np

R = Path(__file__).resolve().parents[1]
B = R.parent / "program_families"
D = B / "portal/derived"
P = B / "atlas/foundation"
V = R.parent / "program_discovery/discovery/viz"
U = R / "core/data"


def read(f):
    return pd.read_csv(
        f, sep="\t", keep_default_na=False, dtype={"dx": str, "disease_id": str, "p": str}
    )


def save(d, f):
    d.to_csv(U / f, sep="\t", index=False, float_format="%.10g")


def readx(f):
    return read(U / f)


code = dict(
    zip(
        "01.01 01.02 01.04 01.07 02.01 02.06 03.02 03.04 03.05 04.01 04.03 04.04 05.01 06.02 08.01 09.01".split(),
        "RA SLE SjD JDM CD MASH COPD CF Rhinitis MS AD PD ASCVD ADerm Perio Sepsis".split(),
    )
)
