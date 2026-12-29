from profiles_base14 import *
from concurrent.futures import ThreadPoolExecutor
import re

items = json.loads((P / "profiles.json").read_text())


def verify(r):
    with np.load(P / "cache" / (r["key"] + ".npz"), allow_pickle=False) as h:
        assert not set(h.files) - {"feature", "gene", "samples", "mean", "median", "sd", "iqr", "p"}
        x = h["mean"]
        n = h["samples"]
        s = h["sd"]
        q = h["iqr"]
        g = h["gene"]
        med = h["median"]
        assert len(x) == r["rows"] and np.all(np.diff(x) <= 0) and np.isfinite(x).all()
        assert np.isfinite(med).all() and np.all(q >= 0) and np.all(s[n > 1] >= 0)
        assert np.all(n >= 1) and np.all(n <= r["samples"]) and np.isnan(h["p"]).all()
        assert (g != b"").sum() == r["mapped"]
        return dict(
            key=r["key"],
            project=r["project"],
            assay=r["assay"],
            rows=len(x),
            samples=r["samples"],
            mapped=r["mapped"],
            source=r["project"].split("/")[0],
            matrix_type="standard"
            if r["platform"].startswith("GPL") or r["platform"] == "NCBI"
            else "supplement",
            platform=r["platform"],
        )


with ThreadPoolExecutor(8) as pool:
    dq = pd.DataFrame(pool.map(verify, items))
dq.to_csv(P / "profiles_audit.tsv", sep="\t", index=False)
print(
    dq.groupby(["matrix_type", "assay"]).agg(
        tables=("key", "size"),
        projects=("project", "nunique"),
        features=("rows", "sum"),
        samples=("samples", "sum"),
        mapped=("mapped", "sum"),
    )
)
print(dq.project.nunique(), len(dq), dq.rows.sum(), dq.samples.sum(), dq.mapped.sum())
print(dq.groupby("source").project.nunique())
regs = v.merge(
    dq.groupby(["project", "assay"]).key.size().reset_index(), on=["project", "assay"], how="left"
)
regs["tables"] = regs.key.fillna(0).astype(int)
regs = regs.drop(columns=["key", "access"])
regs.to_csv(P / "profiles_disposition.tsv", sep="\t", index=False)
print(pd.crosstab(regs.assay, regs.tables > 0))
