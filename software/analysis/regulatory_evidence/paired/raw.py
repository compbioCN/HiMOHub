from pathlib import Path
import pandas as pd, numpy as np

W = Path(__file__).resolve().parent
R = W.parents[1]
D = R / "source_registry/tables"
f = pd.read_table(D / "manifest.tsv", low_memory=False)
m = pd.read_table(D / "observations.tsv.gz", dtype=str, low_memory=False)
a = pd.read_table(D / "geo_samples.tsv.gz", dtype=str)
if __name__ == "__main__":
    for k in [
        "148871",
        "148877",
        "345856",
        "278120",
        "MTAB-11972",
        "MTAB-3201",
        "MTAB-11144",
        "71370",
    ]:
        print(k)
        u = f[f.projects.str.contains(k, na=False)]
        print(u[["name", "expected_bytes"]].drop_duplicates().head(6).to_string(index=False)[:480])
        h = a[a.project.str.contains(k, na=False)]
        if len(h):
            print(h[["platform", "tissue", "time_raw"]].value_counts(dropna=False).head(6))
            print(h.characteristics_json.iloc[0][:280])
        print(u.path.head(1).to_list())
