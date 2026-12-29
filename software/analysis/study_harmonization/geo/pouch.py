"""Separate metadata-only summaries. No count reconstruction."""

from joined import *

g = "162335"
pr = gse(g)
tags = [r["file_id"] for r in configs(g) if r["name"].startswith("GSE162335_SingleCell")]
(md,) = [tag for tag in tags if "Metadata" in single(tag)["name"]]
(bc,) = [tag for tag in tags if "Barcodes" in single(tag)["name"]]
(m,) = [tag for tag in tags if "mtx" in single(tag)["name"]]
with gzip.open(cp(m), "rt") as f:
    assert "real" in next(f)
    ng, nc, nn = map(int, next(f).split())
    assert float(next(f).split()[2]) % 1 != 0
meta = list(csv.DictReader(gzip.open(cp(md), "rt"), delimiter="\t"))
ids = [s["orig.ident"] + ":" + s["Barcodes"] for s in meta]
x = vec(bc)
assert set(ids) == set(x) and len(ids) == len(set(ids)) == len(x) == nc
sums = collections.Counter()
detail = collections.Counter()
status = {}
for s in meta:
    name = s["orig.ident"]
    q = s["pouch.status"]
    if name in status:
        assert status[name] == q
    status[name] = q
    if (
        float(s["nCount_RNA"]) >= 500
        and float(s["nFeature_RNA"]) >= 200
        and float(s["pct_mito"]) <= 20
    ):
        sums[name] += 1
        detail[name, s["MajorPopulations"]] += 1
lbl = sorted({t for d, t in detail})
root = here / "composition_only"
out = [
    dict(
        project=pr,
        sample=donor(pr, d),
        group=status[d],
        annotation=t,
        n=detail[d, t],
        total=sums[d],
        fraction=detail[d, t] / sums[d],
    )
    for d in sorted(status)
    for t in lbl
]
tab(root / "GSE162335.tsv", out)
tab(
    root / "inputs.tsv",
    [dict(project=pr, file_id=k, sha256=sha(k), name=single(k)["name"]) for k in tags],
)
print("Composition_only", len(status), nc, sum(sums.values()), lbl)
