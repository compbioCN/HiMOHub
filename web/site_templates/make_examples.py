"""Build the click-through examples and the TSV/ZIP downloads from the same source."""

from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import csv, io, hashlib, json, re
import numpy as np

D = Path(__file__).resolve().parent
old = D.parent / "matrix_workspace"
S = D / "sample"
A = D / "assets"
E = D / "examples"
E.mkdir(exist_ok=True)
other = json.loads((S / "info.json").read_text())
info = {
    "cluster": dict(
        title="Match four cell clusters to the atlas",
        accession="CELLxGENE",
        idx=0,
        description="4 clusters · 85 programs",
        synthetic=False,
        unit="Mean log-normalized expression",
    ),
    "bulk": dict(
        title="Atopic dermatitis and healthy skin",
        accession="GSE230200",
        idx=612,
        description="24 samples · 18 donors",
        synthetic=False,
        unit="Normalized log expression",
    ),
    **{k: other[k] for k in ("counts", "protein", "beta", "metabolite", "microbe", "other")},
}
options = dict(
    re.findall(
        r"\['([a-z]+)','([^']+)'\]", (A / "workspace47.js").read_text().split("const box=")[0]
    )
)
assert set(options) == set(info)
hints = {
    "cluster": "Use human gene symbols in rows and one column per cluster. Average log-normalized expression across cells or nuclei within each cluster.",
    "bulk": "Use human gene symbols in rows and one column per sample. Use normalized log expression. For pseudobulk, analyze one cell type at a time.",
    "counts": "Use raw, nonnegative integer counts per gene and sample. Keep all genes. Libraries are normalized to log₂(CPM + 1).",
    "protein": "Use one protein per row and one sample per column. Supply log₂ abundance or Olink NPX. Mark missing measurements as NA.",
    "beta": "Use one CpG or region per row and one sample per column. Enter β values from 0 to 1.",
    "metabolite": "Use one metabolite or lipid per row and one sample per column. Supply normalized log₂ abundance. Mark missing values as NA.",
    "microbe": "Use one taxon per row and one sample per column. Enter nonnegative integer read counts, including zeros.",
    "other": "Use unique feature names in rows and one sample per column. Enter comparable numeric values on the same scale.",
}
details = {
    "cluster": "CELLxGENE 56bbabcb-3968-4206-8e0b-4a7d6bda5195. Four cluster means from a study in the atlas. These profiles overlap the matching reference.",
    "bulk": "GSE230200. The 24 sample profiles represent 10 donors with atopic dermatitis and 8 controls. Repeated samples are averaged within each donor and group. Rows with missing values or ambiguous symbols are omitted.",
}
links = {
    "cluster": "HiMOHub study 0 · /study?id=0",
    "bulk": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230200",
}
sections = (S / "README.md").read_text().split("\n## ")[1:]
for section in sections:
    for k in other:
        if " · " + k + ".tsv" in section:
            links[k] = re.search(r"\]\((https://[^)]+)\)", section).group(1)
            details[k] = section.strip().split("\n\n")[-1]


def glyph(kind, mat):
    # Spark plots are derived from the example data. They are purely visual previews.
    x = np.genfromtxt(
        io.StringIO("\n".join("\t".join(r[1:]) for r in mat[1:])), delimiter="\t", dtype=float
    )
    a = ['<svg viewBox="0 0 80 44" xmlns="http://www.w3.org/2000/svg">']
    c = ["#246da5", "#63b0a3", "#ef8468", "#7b6ab1", "#efb155", "#b7d5e8"]

    def bar(i, j, w, h, col):
        a.append(f'<rect x="{i:.1f}" y="{j:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{col}"/>')

    if kind == "microbe":
        f = x / x.sum(axis=0)
        top = f[np.argsort(-f.mean(axis=1))[:5]]
        for i, vals in enumerate(np.vstack([top, 1 - top.sum(axis=0)]).T[:13]):
            t = 42
            for j, v in enumerate(vals):
                h = v * 40
                t -= h
                bar(2 + 6 * i, t, 4.8, h, c[j])
    elif kind == "beta":
        h = np.histogram(x[np.isfinite(x)], 19, (0, 1))[0]
        for i, v in enumerate(h):
            y = v / h.max() * 40
            bar(2 + i * 4, 42 - y, 3.4, y, c[0 if i < 9 else 2])
    elif kind in ("counts", "metabolite", "protein", "other"):
        if kind == "counts":
            x = np.log2(1 + x * 1e6 / x.sum(axis=0))
        x = x[np.all(np.isfinite(x), axis=1)]
        assert len(x) > 1
        x = x[np.argsort(-x.std(axis=1))[:1000]]
        x = x - x.mean(axis=1)[:, None]
        v, w = np.linalg.eigh(x.T @ x)
        values = w[:, -2:][:, ::-1]
        a.append('<path d="M2 1V42H79" fill="none" stroke="#6a83a0"/>')
        gr = [r[1] for r in meta[1:]]
        for j, (u, v) in enumerate((values - values.min(axis=0)) / np.ptp(values, axis=0)):
            a.append(
                f'<circle cx="{6 + u * 69:.1f}" cy="{4 + v * 34:.1f}" r="1.65" fill="{c[2 if gr[j] == gr[0] else 0]}" fill-opacity=".85"/>'
            )
    else:
        vals = x[np.argsort(-x.std(axis=1))[:12]]
        z = ((vals - vals.mean(axis=1)[:, None]) / vals.std(axis=1)[:, None]).T[:6]
        for i, row in enumerate(z):
            for j, v in enumerate(row):
                bar(
                    2 + 6.4 * j,
                    2 + 40 * i / len(z),
                    5.9,
                    40 / len(z) - 0.6,
                    "#276D9F"
                    if v < -0.8
                    else "#f28671"
                    if v > 0.8
                    else "#c6dcef"
                    if v < 0
                    else "#fae0db",
                )
    (A / f"preview50-{kind}.svg").write_text("".join(a) + "</svg>")


hashes = {}
for k, row in info.items():
    src = {"cluster": old / "refs/demo47.tsv", "bulk": old / "sample/bulk.tsv"}.get(
        k, S / (k + ".tsv")
    )
    group = old / "sample/groups.tsv" if k == "bulk" else S / (k + "-groups.tsv")
    text = src.read_text()
    groups = group.read_text() if k != "cluster" else ""
    tab = lambda val: list(csv.reader(io.StringIO(val), delimiter="\t"))
    mat, meta = tab(text), tab(groups)
    assert not row["synthetic"] and len(mat) > 1 and len(mat[0]) >= 2
    assert not meta or mat[0][1:] == [r[0] for r in meta[1:]]
    n = len(mat[0]) - 1
    picks = [1, 2, 3]
    if meta:
        b = next(i for i, r in enumerate(meta[1:], 1) if r[1] != meta[1][1])
        picks = [1, 2 if b > 2 else 3, b]
    preview = [
        r
        for r in mat[1:]
        if all(r[i] not in ("NA", "") for i in picks) and len({r[i] for i in picks}) > 1
    ][:3]
    example = [[r[i] for i in [0] + picks] for r in [mat[0]] + preview]
    row.update(
        hint=hints[k],
        features=len(mat) - 1,
        samples=n,
        preview=example,
        groups=[meta[i] for i in [0] + picks] if meta else [],
        detail=details[k],
    )
    files = {k + ".tsv": text}
    if groups:
        files[k + "-groups.tsv"] = groups
    docs = f"HiMOHub | {row['title']}\n{row['accession']} · {row['description']}\n{links[k]}\n\n{details[k]}\n\nOpen Upload & Analyze and select {options[k]}. The example contains {row['unit']}. Choose {k}.tsv as the matrix.\n{hints[k]}\n"
    if groups:
        docs += f"To compare groups, select {k}-groups.tsv in Group table. Sample IDs must match the matrix header. Use the same donor ID for repeats and pairs. All IDs in these files are local to this example.\n"
    docs += "\nClick Analyze. The browser computes results from the supplied files. This example illustrates the workflow. Feature selection, group definitions and adjustments may differ from the full study.\n"
    with ZipFile(E / (k + ".zip"), "w") as z:
        for name, data in [*files.items(), ("README.txt", docs)]:
            if name != "README.txt":
                (E / name).write_bytes(data.encode())
            z.writestr(ZipInfo(name), data.encode(), compress_type=ZIP_DEFLATED)
    hashes[k] = {name: hashlib.sha256(data.encode()).hexdigest() for name, data in files.items()}
    (A / f"demo50-{k}.js").write_text(
        "self.demo47=" + json.dumps({"matrix": text, "meta": groups}, ensure_ascii=False) + ";\n"
    )
    glyph(k, mat)
    print(k, len(mat) - 1, n)
(A / "samples50.js").write_text("window.samples50=" + json.dumps(info, ensure_ascii=False) + ";\n")
(D / "audit/checksums.json").write_text(json.dumps(hashes, indent=2))
