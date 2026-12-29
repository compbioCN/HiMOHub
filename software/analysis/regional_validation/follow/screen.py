from pathlib import Path
import pandas as pd, numpy as np

D = Path(__file__).resolve().parent
R = D.parents[1]
S = R / "source_registry/tables"
m = pd.read_table(S / "geo_samples.tsv.gz", dtype=str, keep_default_na=False)
h = m[["title", "source_name", "characteristics_json"]].agg(" ".join, axis=1)
m["ref"] = h.str.contains(
    r"(?i)non[-_ ]?(?:involved|lesion|inflam)|uninvolved|uninflamed|\bNL\b|\bNLS\b|non[-_ ]?affected|unaffected|non[-_ ]?diseased"
)
m["time"] = h.str.contains(
    r"(?i)week|mo[nth]+|therapy|treat|visit|baseline|post|\bBL\b|\bW[0-9]+|week|day [0-9]"
)
m["post"] = h.str.contains(r"(?i)week [^0]|(?:W|wk)[- _]?[1-9]|post|after")
m.to_pickle(D / "private/meta.pkl")
for k, g in m.groupby("project"):
    if len(g) < 12 or not g.ref.any() or not g.time.any():
        continue
    print(
        k[7:],
        g.platform.iloc[0],
        g.disease_id.mode()[0],
        len(g),
        g.donor_id.nunique(),
        g.time.sum(),
        g.post.sum(),
        g.ref.sum(),
        " ".join(g.tissue_raw.unique()[:2])[:30],
        g.title.iloc[0][:45],
    )
