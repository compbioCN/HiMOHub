"""Recompute equal-source paired transcript slopes using public effect estimates."""

from pathlib import Path
import csv, json, io
from functools import lru_cache
import numpy as np
from scipy import stats as st

root = Path(__file__).resolve().parents[1] / "convergence/public"
names = {"Early": "Early response", "S100": "S100 without CXCL8", "Tcell": "Cytotoxicity"}


@lru_cache(maxsize=1)
def records():
    with (root / "Bulk_pairs.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def result(drop=""):
    data = records()
    sizes = {r["project"]: int(r["n"]) for r in data}
    if drop == "largest":
        drop = max(sizes, key=sizes.get)
    if drop and drop not in sizes:
        raise ValueError("Choose a listed study.")
    output = []
    qsets = []
    for choice in ["All", "No skin or gut", "Disease means"]:
        for label in names:
            u = [
                r
                for r in data
                if r["project"] != drop
                and r["outcome"] == label
                and (
                    choice != "No skin or gut"
                    or r["site"] not in ["Intestine_unspecified", "Ileum", "Skin", "Colon"]
                )
            ]
            columns = ["CXCL8_S100A12", "CXCL9_10", "delta"]
            a = np.array([[float(r[k]) for k in columns] for r in u])
            if choice == "Disease means":
                group = np.array([r["disease"] for r in u])
                a = np.array([a[group == k].mean(axis=0) for k in sorted(set(group))])
            y = a[:, -1]
            t = st.ttest_1samp(y, 0)
            lo, hi = t.confidence_interval()
            qsets.append(t.pvalue)
            output.append(
                dict(
                    program=names[label],
                    scope=choice,
                    units=len(y),
                    sources=len(u),
                    observations=sum(int(r["n"]) for r in u),
                    **dict(zip(columns, a.mean(0))),
                    lo=lo,
                    hi=hi,
                    p=t.pvalue,
                )
            )
    for r, q in zip(output, st.false_discovery_control(qsets)):
        r["q"] = q
        r["excluded"] = drop or "None"
    return dict(excluded=drop, sizes=sizes, rows=output)


def serve(args):
    out = result(args.get("exclude", ""))
    if args.get("format") == "tsv":
        f = io.StringIO()
        z = csv.DictWriter(f, fieldnames=out["rows"][0].keys(), delimiter="\t")
        z.writeheader()
        z.writerows(out["rows"])
        return "text/tab-separated-values", f.getvalue(), "HiMOHub_F2_recalculated.tsv"
    return "application/json", json.dumps(out, allow_nan=False), None
