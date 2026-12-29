"""Build and verify the per-project coverage ledger."""

from pathlib import Path
import json, csv, numpy as np

H = Path(__file__).resolve().parent
D = H / "data5"
P = H.parents[1] / "cellular_landscape"
book = json.loads((D / "sets.json").read_text())
clinical = json.loads((D / "clinical.json").read_text())
clinical.pop("results")
n_lr = len(json.loads((D / "pairs.json").read_text()))
rows = []
totals = []
for i in range(260):
    item = json.loads((D / str(i) / "info.json").read_text())
    reg = json.loads((P / "cellstate/data" / str(i) / "tf.json").read_text())
    assert item["n"] == reg["profiles"]
    for key, x in item["levels"].items():
        assert len(x["n"]) == len(set(x["labels"])) and sum(x["n"]) == item["n"]
        assert len(x["groups"]) == len(list((D / str(i) / key).glob("[0-9]*.npy")))
        assert all((D / str(i) / key / (str(j) + ".npy")).exists() for j in x["groups"])
        with np.load(D / str(i) / key / "cci.npz") as y:
            assert int(y["count"].sum()) == x["cci"] and np.all(y["count"] <= y["tested"])
        rows.append(
            dict(
                id=i,
                project=item["project"],
                profiles=item["n"],
                grouping=key,
                n_groups=len(x["n"]),
                ranked_groups=len(x["groups"]),
                gsea=sum(x["sets"].values()),
                tf_overlap=x["tf"],
                tf_signed=reg["counts"][key],
                lr_tested=x["tested"],
                lr_expressed=x["cci"],
                lr_unique=x["pairs"],
                **x["sets"],
            )
        )
cols = ["gsea", "tf_overlap", "tf_signed", "lr_tested", "lr_expressed"]
overview = [
    dict(
        id=i,
        project=rows[i * 3]["project"],
        profiles=rows[i * 3]["profiles"],
        **{col: sum(r[col] for r in rows[i * 3 : i * 3 + 3]) for col in cols},
    )
    for i in range(260)
]


def tsv(f, table):
    with (H / f).open("w") as out:
        w = csv.DictWriter(out, list(table[0]), delimiter="\t")
        w.writeheader()
        w.writerows(table)


tsv("coverage.tsv", overview)
tsv("groups.tsv", rows)
meta = dict(
    projects=260,
    profiles=sum(x["profiles"] for x in overview),
    gene_sets=len(book["terms"]),
    lr_pairs=n_lr,
    collections=list(book["ranges"]),
    clinical=clinical,
)
for key in cols:
    meta[key] = dict(
        projects=sum(bool(r[key]) for r in overview), rows=sum(r[key] for r in overview)
    )
print(meta)
for key in cols:
    print(key, [x["id"] for x in overview if not x[key]][:80])
assert meta["profiles"] == 23031807
(D / "summary.json").write_text(json.dumps(meta))
