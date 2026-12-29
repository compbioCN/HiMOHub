from lib import *

a = sorted(
    [z for f in Path("models").glob("*.summary") for z in read(str(f))], key=lambda x: x["contrast"]
)
assert len(a) == len({x["contrast"] for x in read("design.tsv")}) == 53
assert all(
    (Path("models") / (r["contrast"] + ".tsv.gz")).is_file() and r["project"] not in prior
    for r in a
)
write("summary.tsv", " ".join(a[0]) + " modality", ([*r.values(), "DNA_methylation"] for r in a))
print(
    len(a),
    len({z["project"] for z in a}),
    sum(int(z["tested"]) for z in a),
    sum(int(z["q05"]) for z in a),
)
