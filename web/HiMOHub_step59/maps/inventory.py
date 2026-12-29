from pathlib import Path
from collections import Counter, defaultdict
import json, csv, re, hashlib, itertools

here = Path(__file__).resolve().parent
root = here.parents[1]
b = root / "HiMOHub_step30/bulk31"
src = b / "sources"
models = b.parent / "sc30/bulk"
regall = json.loads((b.parent / "index/catalog.json").read_text())["rows"]
visible = set(json.loads((root / "HiMOHub_step44/counts/visible_idx.json").read_text()))
with (root / "HiMOHub_step48/portal/release/coverage.tsv").open() as fh:
    catalog = {
        int(r["idx"]): r for r in csv.DictReader(fh, delimiter="\t") if r["assay"] == "Microarray"
    }
regs = {r["idx"]: r for r in regall if r["idx"] in visible and r["idx"] in catalog}
assert set(regs) == set(catalog)
index = json.loads((b / "index.json").read_text())


def info():
    for i in regs:
        for m in index[str(i)]["matrices"]:
            k = m["key"]
            d = json.loads((b / "data" / f"{k}.json").read_text())
            g = d["platform"]
            meta = "|".join(regs[i]["platform"])
            yield dict(
                idx=i,
                key=k,
                project=d["project"],
                g=g,
                platform=meta,
                features=m["measured"],
                gene_before=m["mapped_genes"],
                nm=m["n"],
                prior=d.get("prior") or "",
            )


def before(k):
    if (src / (k + ".txt")).is_file():
        with (src / (k + ".txt")).open() as f:
            ids, genes = zip(*(line.rstrip("\n").split("\t") for line in f))
        return list(ids), list(genes)
    ids = (models / (k + ".genes")).read_text().splitlines()
    return ids, ids


def tsv(name, rows):
    rows = list(rows)
    with (here / (name + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    inv = []
    for r in info():
        k = r["key"]
        if (src / (k + ".txt")).is_file():
            ids = [
                s.strip().split("\t")[0] for s in itertools.islice((src / (k + ".txt")).open(), 4)
            ]
            r.update(example=" ".join(ids))
        else:
            r.update(example="model")
        inv.append(r)
    tsv("inventory", inv)
    print(
        len(regs),
        len(inv),
        Counter((row["gene_before"] == 0, row["example"] == "model") for row in inv),
    )
    for i in regs:
        if not index[str(i)]["matrices"]:
            print("no matrix", i, index[str(i)]["project"])
    bad = [r for r in inv if not r["gene_before"]]
    tsv("missing", bad)
    for (g, meta), ll in itertools.groupby(
        sorted(bad, key=lambda a: a["g"]), (lambda r: (r["g"], r["platform"]))
    ):
        l = list(ll)
        r = l[0]
        print(
            g, len(l), r["idx"], r["features"], r["example"][:57], meta if g[0:3] != "GPL" else ""
        )
