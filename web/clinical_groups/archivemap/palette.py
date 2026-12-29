from pathlib import Path
import csv, io, zipfile

cache = Path(__file__).resolve().parents[2] / "cross_tissue/static/cache/visual30"


def palette(i, key, labels, counts):
    with zipfile.ZipFile(cache / f"{i}.zip") as z:
        rows = [
            v
            for v in csv.DictReader(
                io.StringIO(z.read("group_counts.tsv").decode()), delimiter="\t"
            )
            if v["field"] == key
        ]
    order = sorted(range(len(counts)), key=lambda j: -counts[j])
    colors = [None] * len(labels)
    assert len(rows) == len(labels)
    for k, v in zip(order, rows):
        assert (labels[k], counts[k]) == (
            v["label"].split(" · ")[0] if key == "subtype" else v["label"],
            int(v["profiles"]),
        ), (i, key, k, labels[k], v)
        colors[k] = v["color"]
    return colors


if __name__ == "__main__":
    import json

    for i in range(260):
        fields = json.load(open(f"../../cellular_landscape/perstudy/data/{i}/info.json"))["fields"]
        for k in ["local", "subtype", "lineage"]:
            palette(i, k, [r["label"] for r in fields[k]], [r["n"] for r in fields[k]])
