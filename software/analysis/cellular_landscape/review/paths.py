from pathlib import Path
import os

W = Path(__file__).resolve().parents[1]
B = W.parent / "epithelial_states"


def link(s):
    t = W / s.relative_to(B)
    if not t.exists() and not t.is_symlink():
        t.symlink_to(s)


for p in B.iterdir():
    if p.is_dir() and p.name not in [
        "portal",
        "server",
        "output",
        "release",
        "review",
        "__pycache__",
    ]:
        link(p)
(W / "server/paper").mkdir(exist_ok=True, parents=True)
for p in (B / "server").iterdir():
    if p.name != "paper":
        link(p)
for p in (B / "output").iterdir():
    if p.name not in ["F3", "F3.json"]:
        link(p)
for p in (B / "release").iterdir():
    if p.name not in ["findings.tsv"]:
        link(p)
for p in (B / "server/paper").glob("*.json"):
    if p.name not in ["F3", "F3.json"]:
        link(p)
