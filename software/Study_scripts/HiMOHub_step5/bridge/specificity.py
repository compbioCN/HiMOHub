"""Direct saliva disease-control comparisons, avoiding subtraction of unrelated errors."""

from bc import *
import openpyxl, zipfile, io

(source,) = [v for v in rows(B / "multi/sources.tsv") if v["project"] == "PRIDE/PXD007535"]
with zipfile.ZipFile(getpath(source)) as f:
    (name,) = [n for n in f.namelist() if "105979_" in n]
    sheet = openpyxl.load_workbook(
        io.BytesIO(f.read(name)), read_only=True, data_only=True
    ).worksheets[0]
    data = list(sheet.iter_rows(min_row=2, values_only=True))
columns = data[0][3:]
labels = {v["sample"]: v["arm"] for v in rows(B / "multi/saliva_srm_specimens.tsv")}
ann = {v["feature"]: v["gene"] for v in rows(B / "multi/saliva_srm_annotation.tsv")}
assert len(labels) == 69 and all(labels[v[2]] == v[1] for v in data[1:])
arm = np.array([v[1] for v in data[1:]])
matrix = np.array(
    [[float(v) if v not in ("NA", None) else np.nan for v in r[3:]] for r in data[1:]]
)
out = []
for c in ("Aggressive", "Chronic"):
    reference = {
        v["feature"]: v["effect"]
        for v in ex(
            "select feature,effect from measurement where id=?",
            (437 if c == "Aggressive" else 438,),
        )
    }
    for j, f in enumerate(columns):
        x = matrix[arm == c, j]
        h = matrix[arm == "Healthy", j]
        u = matrix[arm == "Gingivitis", j]
        if f in reference:
            assert abs(x.mean() - h.mean() - reference[f]) < 1e-9
        if not np.isfinite(x).all() or not np.isfinite(u).all():
            continue
        vx = x.var(ddof=1) / len(x)
        vu = u.var(ddof=1) / len(u)
        s = np.sqrt(vx + vu)
        if s < 1e-9:
            continue
        df = (vx + vu) ** 2 / (vx**2 / (len(x) - 1) + vu**2 / (len(u) - 1))
        e = x.mean() - u.mean()
        b = t.ppf(0.975, df) * s
        out.append(
            dict(
                project="PRIDE/PXD007535",
                case=c,
                reference="Gingivitis",
                feature=f,
                gene=ann[f],
                n1=len(x),
                n0=len(u),
                effect=e,
                lo=e - b,
                hi=e + b,
                p=2 * t.sf(abs(e / s), df),
            )
        )
adjust(out)
write("saliva_specificity.tsv", out)
print(
    len(out),
    sum(v["q"] < 0.05 for v in out),
    [(v["case"], v["gene"], v["effect"], v["q"]) for v in out if v["gene"] == "CLU"],
)
