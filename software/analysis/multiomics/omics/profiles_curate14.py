from profiles14 import *

# GEO lists this study under expression array. GPL13534 is a methylation platform.
items = json.loads((P / "profiles_standard.json").read_text())
items = [r for r in items if r["platform"] != "GPL13534"]
(P / "profiles_standard.json").write_text(json.dumps(items, ensure_ascii=False, allow_nan=False))
stat = read(P / "profiles_standard_status.tsv")
stat.loc[stat.file_id.isin(f[f.project == "GEO/GSE189256"].file_id), "result"] = (
    "ValueError_methylation_not_expression"
)
stat.to_csv(P / "profiles_standard_status.tsv", sep="\t", index=False)
finish()
