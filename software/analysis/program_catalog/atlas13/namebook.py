import pandas as pd
from pathlib import Path

P = Path(__file__).resolve().parent
df = pd.read_csv(P / "labels.txt", header=None, sep="|", names=["name", "short", "theme"])
# The original index renamed program family to signature without reordering.
# Check against that index when available. It is not required for offline replay.
reference = P.parents[1] / "program_families/atlas/families.tsv"
f = pd.read_table(reference).rename(columns={"family": "signature"})
index = P.parent / "portal/derived/families.tsv"
if index.is_file():
    cols = ["signature", "lead", "genes"]
    assert f[cols].equals(pd.read_table(index)[cols])
assert f.signature.tolist() == [f"PF{i:03}" for i in range(1, 86)]
assert len(df) == len(f) == df.name.nunique() == df.short.nunique() == 85
df.insert(0, "signature", f.signature)
df["representatives"] = f.genes.str.split("|", regex=False).str[:6].str.join("|")
df["lead"] = f.lead
df["genes"] = f.genes
if __name__ == "__main__":
    print(df.theme.value_counts())
    df.to_csv(P / "names.tsv", sep="\t", index=False)
