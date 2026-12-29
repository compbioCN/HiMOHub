"""Capture the complete clinical grouping donor matrices before its eligibility filter."""

from pathlib import Path
import os, sys

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parents[1] / "clinical_groups/newde"))
import prepare42 as p42

os.umask(0o077)
p42.D = D / "restore42"
p42.D.mkdir(exist_ok=True)
old = p42.join_matrix
projects = p42.json.loads((p42.P / "differential/catalog.json").read_bytes())["projects"]
project_id = {r["project"]: int(i) for i, r in projects.items()}


def capture(x, cover):
    z, M, genes = old(x, cover)
    assert x.project.nunique() == x.tissue.nunique() == 1
    study = project_id[x.project.iloc[0]]
    part = p42.D / "matrices" / f"new{study}_{x.tissue.iloc[0].lower()}"
    part.mkdir(exist_ok=True, parents=True)
    p42.sp.save_npz(part / "pb.partial.npz", M, compressed=False)
    (part / "pb.partial.npz").replace(part / "pb.npz")
    return z, M, genes


p42.join_matrix = capture
p42.prepare()
