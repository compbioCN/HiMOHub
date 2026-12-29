from panels22 import *
import re

anno = pd.read_table(M / "autosome.tsv").set_index("probe")
g = set(sum(panels.values(), []))
anno = anno[anno.symbol.isin(g)]
print("annotated", anno.shape, anno.region.value_counts(), anno.symbol.nunique(), flush=True)
lines = []
with gzip.open(path("GSE185061_series"), "rt") as f:
    for l in f:
        if l.startswith(("!Sample_title", "!Sample_characteristics_ch1")):
            lines.append(l.strip().replace('"', "").split("\t")[1:])
a = pd.Series(lines[0]).str.extract(r"^(\d+_R\d+C\d+) \[(.*?)(NotIBD|UC_Base|UC_FU)\]$")
a.columns = ["array", "unit", "group"]
for row in lines[1:]:
    n = row[0].split(": ")[0]
    a[n] = pd.Series(row).str.split(": ").str[-1]
assert a.array.is_unique and not a.isna().any().any()
print(
    a.groupby("unit").gender.nunique().value_counts(),
    a.groupby("unit").age.nunique().value_counts(),
    a.groupby("unit").race.nunique().value_counts(),
    a.groupby(["group", "disease status", "time point"]).size(),
    flush=True,
)
assert a.groupby("unit").gender.nunique().max() == 1
a = a.set_index("array")
keep = set(anno.index)
data = {}
with gzip.open(path("GSE185061_Protect"), "rb") as f:
    keys = f.readline().decode().strip().replace('"', "").split("\t")
    assert set(a.index) == set(keys)
    for i, l in enumerate(f):
        v = l.split(b"\t", 1)[0].decode()
        if v in keep:
            data[v] = np.array(
                [
                    q.strip() if q.strip() not in (b"", b"NA") else b"nan"
                    for q in l.split(b"\t")[1:]
                ],
                dtype=float,
            )
        if i % 125000 == 0:
            print(i, len(data), flush=True)
m = pd.DataFrame(data, index=keys).loc[a.index].dropna(axis=1)
assert m.min().min() >= 0 and m.max().max() <= 1
print("matrix", m.shape, flush=True)
pd.to_pickle((a, m, anno.loc[m.columns]), Q / "uc.pkl")
