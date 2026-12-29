from common import *

p = root / "cohort_inventory/therapy"


def read(name):
    return pd.read_csv(p / f"mp_{name}.tsv", sep="\t", dtype={"disease_id": str})


x = read("models").query("role!='reference'").copy()
x["eligible"] = x.modality.isin(["array", "bulk_RNA"])
save(x, "therapy_coverage")
d = read("effects").merge(
    x[x.eligible][["model", "modality", "tissue", "block"]], on="model", validate="m:1"
)
print(d.model.nunique(), d.project.nunique(), d.block.nunique(), d.disease_id.nunique())
assert d.model.nunique() == 61
g = pd.read_csv(p.parent / "atlas/programs.tsv", sep="\t")
d = d.merge(g[["program", "top30"]], on="program", validate="m:1")
d["first"] = d.top30.str.split("|").str[0]
w = (
    d.query("role=='active'")
    .groupby(["program", "project"])
    .effect.median()
    .abs()
    .groupby(level=0)
    .agg(["median", "size"])
)
w = w[w["size"] >= 20].nlargest(8, "median")
print(w)
d["display"] = d.program.map(pd.Series(np.arange(1, 9), index=w.index))
save(d, "treatment")
