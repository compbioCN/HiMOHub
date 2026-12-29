import pandas as pd, numpy as np, json, re, os
from pathlib import Path

W = Path("../..")
P = W / "HiMOHub_step47"
M = W / "HiMOHub_steps34"
R = P / "extra47/release"
MX = W / "HiMOHub_step30/multi31/mat"
read = lambda p: pd.read_table(p, keep_default_na=False, dtype=str)


def both(f):
    return pd.concat(
        [read(M / d / (f + ".tsv")).assign(folder=d) for d in ["methyl", "more_methyl"]],
        ignore_index=True,
    ).query("project!='GSE156669'")


mtx = read(R / "matrices.tsv").query("assay=='DNA methylation'").copy()
mtx["project"] = mtx.project.str[4:]
meta = read(W / "HiMOHub_phase3_final/inventory/methyl_sample_fields.tsv.gz")
meta["project"] = meta.project.str[4:]
s = both("summary")
d = both("design")


def matfor(g):
    return mtx[(mtx.project == g.project) & mtx.key.str.contains(g.file_id[:6])]


if __name__ == "__main__":
    print(len(s), s.project.nunique(), d["sample"].nunique())
    print("unmatched:")
    for g in s.itertuples():
        if not len(matfor(g)):
            print(g.contrast, list(mtx[mtx.project == g.project].key))
    for t in mtx.itertuples():
        if int(t.eligible_pairs or 0) > 0:
            print(
                t.key,
                t.project,
                "yes" if t.project in s.project.values else "NO",
                t.n,
                t.categories,
            )
