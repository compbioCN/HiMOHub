from pathlib import Path
import sys, csv, gzip, re, json

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "multi31"))
from base31 import save, files, R, OUT
import numpy as np, pandas as pd
from pending import groups

index = {r["project"]: i for i, r in enumerate(R) if r["assay"] == "Spatial RNA"}
pending = {
    k: v for k, v in groups.items() if k not in ["GEO/GSE277348", "BioImage Archive/S-BIAD3788"]
}
if __name__ == "__main__":
    for k, a in pending.items():
        i = index[k]
        rows = files(i)
        dcc = [x for x in a if ".dcc" in x["name"]]
        print(k, i, len(a), len(rows), len(dcc))
        print(
            "   ",
            [
                x["name"]
                for x in a
                if ".dcc" not in x["name"]
                and "series_matrix" not in x["name"]
                and ".json" not in x["name"]
            ][:11],
        )
        if not dcc:
            continue
        x = dcc[0]
        f = (gzip.open if x["name"].endswith(".gz") else open)(x["path"], "rt")
        t = f.read().split("<Code_Summary>")[-1].split("</Code_Summary>")[0].strip().splitlines()
        print(len(t), t[:2])
