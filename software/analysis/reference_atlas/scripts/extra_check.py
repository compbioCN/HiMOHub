from records import *

for c in catalog():
    if not c["project"].endswith("GSE118257"):
        continue
    df = pd.read_pickle(cache(c["unit"]) / "obs.pkl")
    print(df[["total", "ng", "ncommon", "mt"]].quantile([0, 0.25, 0.5, 0.9, 0.95, 1]))
    print(df.arm.value_counts())
    print(list(read(Path(c["path"]) / "genes.tsv"))[:3])
