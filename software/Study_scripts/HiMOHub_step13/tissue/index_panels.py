from source import *

fig = read(here / "results.tsv")
x = pd.concat([read(here / (f + ".tsv")) for f in fig.figure])
assert len(x) == 78 and x.panel.is_unique
for a in x.itertuples():
    assert (here.parent / "output" / a.figure / "panels" / (a.panel + ".pdf")).is_file()
    for k in a.files.split(";"):
        assert (here.parent / k).is_file(), k
x[["figure", "panel", "data", "legend"]].to_csv(here / "panels.tsv", sep="\t", index=False)
x[["figure", "panel", "source", "files"]].to_csv(here / "all_inputs.tsv", sep="\t", index=False)
