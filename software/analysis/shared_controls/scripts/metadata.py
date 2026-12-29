from collections import defaultdict as dd, Counter
import csv, sys

p = "../source_registry/tables/"
a = dd(lambda: dd(set))
t = dd(Counter)
for r in csv.DictReader(open(p + "h5_observations.tsv"), delimiter="\t"):
    tag = r["file_id"][:6]
    if r["primary"] in ("false", "0", "False"):
        continue
    tpl = (r["tissue"][:22], r["disease"][:28])
    a[tag][tpl].add(r["donor"])
    t[tag][tpl] += int(r["observations"])
for r in csv.DictReader(open(p + "h5_inventory.tsv"), delimiter="\t"):
    tag = r["file_id"][:6]
    if tag in sys.argv:
        print(
            tag,
            "primary",
            r["n_primary"],
            *[f"{x}_{y}={len(a[tag][(x, y)])}({k})" for (x, y), k in t[tag].most_common(10)],
        )
        if "--detail" in sys.argv:
            print(r["obs_columns"][:440], r["cell_type_labels"][:190])
