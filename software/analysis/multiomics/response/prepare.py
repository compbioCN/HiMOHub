from pathlib import Path
import pandas as pd, sqlite3, os

p = Path("../../bulk_contrasts/therapy")
Path("work").mkdir(exist_ok=True)


def d(n):
    return pd.read_table(p / (n + ".tsv"), keep_default_na=False, dtype=str)


def out(x, file):
    x.to_csv(file + ".tsv", sep="\t", index=False)


src = d("staged").set_index("filename").source.to_dict()
s = d("plan")
s = s[s.src != "sc"].copy()
s["fn"] = s.fn.map(lambda f: src.get(Path(f).name, f))
assert all(os.access(v, os.R_OK) for v in s.fn)
out(s, "plan")
out(d("members").query("model in @s.model"), "members")
u = d("models").query("model in @s.model")
out(u, "models")
db = [
    sqlite3.connect(f"file:../../{f}?mode=ro&immutable=1", uri=True)
    for f in ["study_harmonization/HiMOHub_atlas.sqlite", "assay_comparisons/assay_comparisons.sqlite"]
]
for k in s.model:
    v = pd.read_sql(
        "select feature,gene from measurement where id=? and gene!=''",
        db[int(k.startswith("B"))],
        params=[int(k[1:])],
    )
    out(v.drop_duplicates("gene", keep=False), "work/" + k + ".map")
g = pd.read_table("../../program_catalog/atlas13/genes.tsv")
out(g[["gene"]].drop_duplicates(), "work/target")
x = (p / "rank.R").read_text()
Path("rank14.R").write_text(x)
print(u.role.value_counts())
