"""Resolve mature miRNA arms and distinct circRNA junctions in the same gingival specimens."""

import os, sys, gzip, csv, hashlib, subprocess
from pathlib import Path
import pandas as pd, numpy as np

P = Path(__file__).resolve().parent
ROOT = P.parents[1]
OUT = P / "oral"
OUT.mkdir(exist_ok=True)
os.chdir(OUT)


def write(d, name):
    d.to_csv(name + ".tsv", sep="\t", index=False)


s = pd.read_csv(ROOT / "source_registry/tables/manifest.tsv", sep="\t", dtype=str)
s = s[s.projects.str.contains("GSE189022|GSE352949", na=False)].copy()
s["actual_sha256"] = s.path.map(
    lambda path: hashlib.file_digest(open(path, "rb"), "sha256").hexdigest()
)
write(s, "sources")
for r in s.itertuples():
    if "matrix" in r.name:
        with gzip.open(r.path, "rt") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        if "189022" in r.name:
            sample = pd.DataFrame(
                {
                    "library": rows[31][1:],
                    "key": [v.split()[0] for v in rows[30][1:]],
                    "fraction": [v.split(": ")[1] for v in rows[42][1:]],
                    "periodontitis": [v.endswith("positive") for v in rows[40][1:]],
                    "redondo": [v.endswith("positive") for v in rows[41][1:]],
                }
            )
            assert (sample.groupby("key").fraction.nunique() == 2).all()
            assert (sample.key.str.startswith("A") == sample.redondo).all()
            assert (~sample.key.str.startswith("C") == sample.periodontitis).all()
            write(sample, "specimens")
        else:
            matrix = pd.DataFrame(rows[64:-1], columns=rows[63])
            assert matrix.ID_REF.nunique() == len(matrix) == 13566
            assert rows[63][1:] == rows[30][1:]
            assert [v.endswith("normal") for v in rows[39][1:]] == [True] * 6 + [False] * 6
            write(matrix, "circ_array")
            write(
                pd.DataFrame(dict(sample=rows[63][1:], title=rows[29][1:], disease=rows[39][1:])),
                "circ_units",
            )
    else:
        d = pd.read_csv(r.path, sep="\t")
        if "miRNA" in r.name:
            mi = d
        elif "circRNA" in r.name:
            ci = d
        else:
            lo = d
names = sorted(sample.key.unique())
# Check the published two samples per group without distributing specimen keys.
assert [name[:1] for name in names] == list("AABBCC")
for tag, d, key in [("mir", mi, "miRNAName"), ("circle", ci, "CircId"), ("linear", lo, "AccID")]:
    assert d[key].nunique() == len(d)
    assert list(d.columns[-6:]) == names
    write(d[[key] + names], tag + "_counts")
subprocess.run(["Rscript", "--vanilla", str(P / "oral.R")], check=True)


def expression(tag):
    d = pd.read_csv(tag + "_normalized.tsv", sep="\t")
    d["positive"] = d[names[:2]].mean(1) - d[names[4:]].mean(1)
    d["negative"] = d[names[2:4]].mean(1) - d[names[4:]].mean(1)
    d["pooled"] = (d.positive + d.negative) / 2
    return d


def counts(d, threshold, key, tag):
    n = d[names].values
    a = d[[key]].copy()
    a["adequate"] = (n >= threshold).sum(1) >= 4
    a["mean_count"] = n.mean(1)
    q = a.merge(expression(tag), left_on=key, right_on="feature", validate="one_to_one")
    return q.drop(columns="feature")


arm = mi[["miRNAName", "miRNApreName", "mirSequence"]].merge(counts(mi, 10, "miRNAName", "mir"))
arm["unique_sequence"] = ~arm.mirSequence.duplicated(keep=False)
arm["end"] = arm.miRNAName.str.extract(r"-(3p|5p)$")
arm["unique_end"] = ~arm.duplicated(["miRNApreName", "end"], keep=False)
write(arm, "mature")
a = arm[arm.adequate & arm.unique_sequence & arm.unique_end]
pair = a[a.end == "5p"].merge(
    a[a.end == "3p"], on="miRNApreName", suffixes=("_5p", "_3p"), validate="one_to_one"
)
write(pair, "pairs")
junction = ci.iloc[:, :6].merge(counts(ci, 5, "CircId", "circle"))
junction["unique_junction"] = ~junction.duplicated(["CHROM", "start", "end", "strand"], keep=False)
write(junction, "junctions")
linear = counts(lo, 10, "AccID", "linear")
link = junction[junction.unique_junction & junction.adequate].merge(
    linear[linear.adequate],
    left_on="GeneName",
    right_on="AccID",
    suffixes=("_circ", "_linear"),
    validate="many_to_one",
)
h = link.sort_values(["mean_count_circ", "CircId"], ascending=[False, True]).drop_duplicates(
    "GeneName"
)
write(h, "links")
for label, z, u, v in [("pair", pair, "5p", "3p"), ("circle", h, "linear", "circ")]:
    for group in ["pooled", "positive", "negative"]:
        x = z[group + "_" + u]
        y = z[group + "_" + v]
        print(
            label,
            group,
            len(x),
            int((x * y < 0).sum()),
            "range",
            x.min(),
            x.max(),
            y.min(),
            y.max(),
            "rho",
            x.corr(y, method="spearman"),
        )
