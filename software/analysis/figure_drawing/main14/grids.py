from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import pandas as pd
import numpy as np

w = Path(__file__).resolve().parent
rep = w.parents[1] / "reference_atlas/report"
cl = pd.read_table(w.parents[1] / "cellular_landscape/design/public/clusters.tsv")
(w / "source").mkdir(exist_ok=True)
res = []
with ZipFile(
    w / "source/Fig1C_coordinates.zip", "w", compression=ZIP_DEFLATED, compresslevel=6
) as z:
    z.writestr(
        "README.txt",
        "Figure 1C. Occupied map bins from the named reference release (HiMOHub, reference atlas). Each entry counts cells and nuclei in an original display bin (x, y), pooled over assay and sample annotations. Global.tsv counts each profile once. The four local maps (T, MonoMac, Epithelial, Fibroblast) repeat the corresponding subsets and have independent local coordinates. Values are binned embedding coordinates, not tissue distances. Cell classes and named cluster annotations are in Fig1.xlsx. Input files: reference_atlas/report/global.tsv.gz and within.tsv.gz. No donor or cell identifiers.\n",
    )
    for view in ["global", "within"]:
        cat = "lineage" if view == "global" else "cluster"
        dat = pd.read_table(
            rep / (view + ".tsv.gz"), usecols=list(set(["x", "y", "lineage", cat, "n"]))
        )
        assert dat.n.sum() == 23031807
        for k in ["Global"] if view == "global" else ["T", "MonoMac", "Epithelial", "Fibroblast"]:
            sub = dat if view == "global" else dat[dat.lineage == k]
            q = sub.groupby([cat, "x", "y"], as_index=False).n.sum()
            q = q.rename(columns={cat: "label"})
            assert q.n.sum() == (
                23031807 if view == "global" else cl[cl.lineage == k].profiles.sum()
            )
            z.writestr(k + ".tsv", q.to_csv(index=False, sep="\t"))
            print(k, len(q), q.n.sum())
            for label, d in q.groupby("label"):
                res.append(
                    [
                        k,
                        label,
                        len(d),
                        d.n.sum(),
                        np.average(d.x, weights=d.n),
                        np.average(d.y, weights=d.n),
                    ]
                )
pd.DataFrame(
    res, columns=["map", "label", "occupied_bins", "profiles", "mean_bin_x", "mean_bin_y"]
).to_csv(w / "centers.tsv", sep="\t", index=False)
