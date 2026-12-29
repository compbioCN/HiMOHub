"""Synchronize the portal downloads without regenerating unrelated assay records or titles."""

from studies67 import *
from lxml import etree as et
from zipfile import ZipFile
from collections import Counter
import re

N = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
C = {c["key"]: c for p in struct.values() for c in p["contrasts"]}
M = {int(m["id"]): m for m in table(V / "markers/coverage.tsv")}
TRAJ = V / "trajectory"
PATHS = [len(load(TRAJ / "paths" / f"{i}.json")) for i in range(260)]
FIX = load(TRAJ / "fixed/summary.json")["counts"]
expected = Counter(int(r["study"]) for r in table(TRAJ / "paths/inventory.tsv"))
assert PATHS == [expected[i] for i in range(260)]
assert sum(FIX) == load(TRAJ / "fixed/summary.json")["paths"]
for i, m in M.items():
    assert m["project"] == struct[str(i)]["project"]
ST = {s["project"]: s for s in STUDIES}
assert len(C) == S["comparisons"] and len(M) == len(ST) == 260


def details(v):
    return dict(
        donor_contrasts=v["contrasts"],
        donor_gene_models=v["models"],
        proportion_tests=v["abundance_tests"],
        state_paths=PATHS[v["id"]],
        donor_gene_tests=v["gene_tests"],
    )


def readable(d):
    return {k.replace("_", " ").capitalize(): v for k, v in d.items()}


def linked(r):
    if r["assay"] == "sc/snRNA":
        s = ST[r["project"]]
        assert s["profiles"] == int(r["named_profiles"])
        r.update(details(s))
    return r


refs = [linked(r) for r in table(ORIG / "coverage.tsv")]
save_tsv(OUT / "coverage.tsv", refs)
methods = table(ORIG / "methods.tsv")
for a in methods:
    key = a["analysis"]
    if key == "Single-cell / nucleus":
        a["precomputed"] = (
            "Study embedding, expression index, reference atlas labels, QC, H5AD and Seurat files"
        )
        a["scope"] = (
            "Each study uses the retained profiles. Project cell types pool clusters with the same cell type. Atlas labels describe individual profiles."
        )
    if key == "Marker atlas":
        a["on_request"] = (
            "Display bin mean or detection, select atlas type, subtype or project cell type, download TSV"
        )
        a["scope"] = (
            "Pool identically named groups within each annotation level before testing. BH correction within group."
        )
    if key == "Expression graph":
        a["precomputed"] = a["precomputed"].replace("project cluster", "project cell type")
save_tsv(OUT / "methods.tsv", methods)
by_method = {v["analysis"]: v for v in methods}


def changes(sheet, row):
    if sheet == "Overview":
        if row["Measure"] == "Donor comparisons":
            return {
                "Count": S["comparisons"],
                "Interpretation": f"{S['gene_projects']} projects and {S['models']:,} expression models. Other group selections may support descriptive summaries.",
            }
        if row["Measure"] == "Cell proportions":
            return {"Count": S["proportion_tests"]}
        if row["Measure"] == "State ordering":
            return {"Count": sum(PATHS)}
    if sheet == "Guide" and row["Topic"] == "Marker tests":
        return {
            "Interpretation": "Groups with the same name are pooled within each level. Project cell types use cluster assignments. Atlas types and subtypes use profile assignments. Marker tests compare each group with the rest of the study."
        }
    if sheet == "Read me" and row["topic"] == "Precomputed tests":
        return {
            "interpretation": f"{S['gene_projects']} projects have donor expression contrasts and {S['proportion_projects']} have proportion tests. The Clinical sheet preserves prior release counts in the baseline columns. Current results pool identically named subtypes before testing."
        }
    if sheet in ("Studies", "Cell atlas") and row["Assay"] == "sc/snRNA":
        s = ST[row["Project"]]
        result = readable(details(s))
        if sheet == "Cell atlas":
            i = int(row["Study id"])
            assert i == s["id"]
            result.update(
                readable(
                    {
                        k: int(M[i][k])
                        for k in (
                            "local_groups",
                            "lineage_groups",
                            "subtype_groups",
                            "local_tests",
                            "lineage_tests",
                            "subtype_tests",
                        )
                    }
                )
            )
            result["Fixed paths"] = FIX[i]
        return result
    if sheet == "Clinical":
        s = ST[row["project"]]
        assert int(row["id"]) == s["id"]
        return {
            k: s[k]
            for k in ("de", "abundance", "contrasts", "models", "gene_tests", "abundance_tests")
        }
    if sheet in ("Donor contrasts", "Donor models"):
        c = C[row.get("Model set", row.get("contrast"))]
        m = c["models"]
        n = sum(t["genes"] for t in m)
        if sheet == "Donor contrasts":
            return {"Gene models": len(m), "Gene tests": n, "Proportion tests": c["prop_n"]}
        return dict(models=len(m), gene_tests=n, abundance_tests=c["prop_n"])
    if sheet == "Methods" and row["analysis"] in (
        "Single-cell / nucleus",
        "Marker atlas",
        "Expression graph",
    ):
        return {k: v for k, v in by_method[row["analysis"]].items() if k != "analysis"}
    return {}


def value(cell):
    return "".join(cell.itertext())


def cells(row):
    return {re.match("[A-Z]+", v.get("r"))[0]: v for v in row}


def patch(raw, key):
    tree = et.fromstring(raw)
    block = tree.find(N + "sheetData")
    col = {k: value(c) for k, c in cells(block[0]).items()}
    n = 0
    for item in block[1:]:
        r = {col[k]: c for k, c in cells(item).items()}
        updates = changes(key, {k: value(c) for k, c in r.items()})
        if updates:
            n += 1
        for k, v in updates.items():
            cell = r[k]
            if str(v) == value(cell):
                continue
            if isinstance(v, int) and cell.get("t") == "n":
                assert cell.get("t") == "n", (key, k, value(cell), v)
                cell.find(N + "v").text = str(v)
            else:
                assert cell.get("t") == "inlineStr"
                cell.find(N + "is/" + N + "t").text = str(v)
    expected = {
        "Overview": 3,
        "Guide": 1,
        "Read me": 1,
        "Studies": 260,
        "Cell atlas": 260,
        "Clinical": 260,
        "Methods": 3,
    }
    assert n == expected.get(key, 131), (key, n)
    print(key, n)
    return et.tostring(tree, encoding="utf-8")


def build(name, sheets):
    temporary = OUT / (name + ".tmp")
    with ZipFile(ORIG / name) as source, ZipFile(temporary, "w") as dst:
        for path in source.namelist():
            val = source.read(path)
            if path in sheets:
                val = patch(val, sheets[path])
            dst.writestr(source.getinfo(path), val)
    with ZipFile(temporary) as z:
        assert z.testzip() is None
    temporary.replace(OUT / name)


if __name__ == "__main__":
    for name, items in [
        (
            "HiMOHub31.xlsx",
            {1: "Overview", 3: "Guide", 4: "Studies", 9: "Cell atlas", 10: "Donor contrasts"},
        ),
        ("coverage46.xlsx", {1: "Read me", 5: "Clinical", 6: "Donor models", 9: "Methods"}),
    ]:
        build(name, {f"xl/worksheets/sheet{i}.xml": k for i, k in items.items()})
