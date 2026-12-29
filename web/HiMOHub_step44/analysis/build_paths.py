"""Freeze all connected study, site, assay and lineage graphs ahead of publication."""

import json, csv
import order44 as order
import numpy as np

out = order.BASE
out.mkdir(exist_ok=True)
with (out / "inventory.tsv").open("w") as z:
    w = csv.writer(z, delimiter="\t")
    w.writerow(
        [
            "study",
            "project",
            "panel",
            "lineage",
            "tissue",
            "modality",
            "label",
            "starts",
            "eligible",
            "graph_profiles",
        ]
    )
    for i in range(260):
        valid = []
        f = order.sc.info(i)
        for p in order.panels(i):
            try:
                arr = order.compute(i, p)
            except ValueError:
                continue
            p["groups"] = [g for g in p["groups"] if "t" + str(g["index"]) in arr]
            j = len(valid)
            np.savez_compressed(out / f"{i}-{j}.npz", **arr)
            w.writerow(
                [
                    i,
                    f["project"],
                    j,
                    *[
                        f["fields"][b][p[a]]["label"]
                        for a, b in [("lin", "lineage"), ("t", "tissue"), ("m", "modality")]
                    ],
                    p["level"],
                    len(p["groups"]),
                    p["n"],
                    len(arr["ix"]),
                ]
            )
            valid.append(p)
        (out / f"{i}.json").write_text(json.dumps(valid))
        print(i, len(valid), flush=True)
