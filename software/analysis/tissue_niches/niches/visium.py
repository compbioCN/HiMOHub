from matrix import *

sys.path.insert(0, str(R / "regulatory_evidence/spatial"))
import extract as ex

A = T / "grid"
A.mkdir(exist_ok=True)
M = {
    "Myeloid": "LST1 CSF1R TYROBP AIF1 FCER1G",
    "T": "TRAC CD3D CD3E CD2",
    "Epithelial": "KRT8 KRT19 EPCAM KRT14 KRT5",
    "Fibroblast": "DCN COL1A2 PDGFRA",
}
Panels = {**M, **{k: P[k] for k in ("Homing", "Remodel", "IFN", "S100", "C1Q", "CXCL")}}
ex.M = A
g = sum([s.split() for s in Panels.values()], [])
assert len(g) == len(set(g))
ex.genes = g
if __name__ == "__main__":
    for src in sys.argv[1:]:
        if src == "skin":
            ex.skin()
        elif src == "gland":
            ex.gland()
        else:
            ex.ten(src)
