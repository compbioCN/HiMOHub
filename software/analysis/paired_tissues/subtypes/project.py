from pathlib import Path
import sys, pandas as pd, numpy as np
from scipy import stats as st

H = Path(__file__).resolve().parent
P = H / "public"
R = H.parents[1]
L = R / "regulatory_evidence/lupus"
G = R / "program_discovery/discovery"
D = R / "differential_expression/differential"
S = R / "regulatory_evidence/spatial"


def read(f):
    return pd.read_table(f, keep_default_na=False, low_memory=False)


def save(x, name, correct=False):
    d = pd.DataFrame(x)
    if correct:
        d["q"] = st.false_discovery_control(d.p)
    assert not set(d) & {"donor", "pair", "sid", "sample_id", "subject_id"}
    d.to_csv(P / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return d


F = read(R / "multiomics/ecology/signatures.tsv")
programs = {"Early": "PF001", "IFN": "PF004", "S100": "PF011", "Matrix": "PF014", "Stress": "PF021"}
mo = {k: F[F.key == x].gene.tolist() for k, x in programs.items()}
tc = {
    "Memory": [1, 4],
    "Naive-like": [2, 3, 6],
    "GZMK": [5],
    "Cytotoxic": [7, 10, 12],
    "Gamma delta": [8],
    "Treg": [9],
    "MAIT-like": [13],
    "IFN-high": [14],
}
mk = dict(
    zip(
        tc,
        [
            "CCR6 IL7R LTB CD40LG",
            "CCR7 LEF1 TCF7 SELL MAL",
            "GZMK CCL5 EOMES CD8A",
            "FGFBP2 GZMH GNLY PRF1 GZMB",
            "TRDC TRGC1 TRGC2",
            "FOXP3 RTKN2 CTLA4 IL2RA IKZF2 TIGIT",
            "SLC4A10 NCR3 TRAV1-2 IL18RAP RORC KLRB1",
            "IFIT1 ISG15 IFI6 MX1",
        ],
    )
)
mk = {k: v.split() for k, v in mk.items()}
# Interferon-high T cells are a natural expression-defined state; remove IFIT1 from the myeloid proxy.
mo = {k: [g for g in m if g not in sum(mk.values(), [])] for k, m in mo.items()}
panels = {**mk, **mo}
genes = sorted(set(sum(panels.values(), [])))


def score(z, g):
    return pd.DataFrame({k: z[[j for j in js if j in z]].mean(axis=1) for k, js in g.items()})


def scale(y):
    return (y - y.mean()) / y.std().replace(0, 1)
