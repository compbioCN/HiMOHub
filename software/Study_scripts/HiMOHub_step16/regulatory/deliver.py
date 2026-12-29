from base import *
from openpyxl.utils import get_column_letter
import json


def check():
    tests = read("interaction_tests.tsv")
    assert len(tests) == 66 and tests.releases.eq(2).sum() == 65 and tests.q.lt(0.05).sum() == 2
    strict = read("strict_replication.tsv")
    assert (
        len(strict) == 122 and strict.gene.nunique() == 83 and strict.within_q.lt(0.05).sum() == 10
    )
    orig = read("original_id_overlap.tsv")
    assert orig.shared.sum() == 29 and orig.iloc[-1].shared == 0
    adj = read("external.tsv")
    assert len(adj) == 3 and np.isclose(adj[adj.gene == "NCF4"].q.iloc[0], 0.01581161092)
    co = read("paired_lineages.tsv")
    for (g, name), r in co.groupby(["gene", "panel"]):
        r = r.set_index("response")
        assert np.isclose(
            r.loc[r.lineage_A.iloc[0], "beta"] - r.loc[r.lineage_B.iloc[0], "beta"],
            r.loc["Difference", "beta"],
        )
    assert load("gingiva_mapped").n.sum() == 61897
    assert not set(load("oral_sets").query("lineage=='Plasma'").gene) & set(
        load("matched_recheck").gene
    )
    d = load("partial_retest").pivot(index=["gene", "probe"], columns="model", values="r")
    assert (d.Plasma.abs() < d.base.abs()).all()
    assert not json.loads((H / "checks.json").read_text())["issues"]


def workbook():
    tables = {
        k: read(k + ".tsv")
        for k in [
            "strict_replication",
            "strict_effect",
            "interaction_tests",
            "interactions",
            "paired_lineages",
            "external",
            "genetic_epithelium",
            "epithelial_replication",
            "paired_subtypes",
            "subtype_models",
            "count_origin",
            "original_id_overlap",
        ]
    }
    for k in [
        "ibd_genes",
        "ibd_genes_joint",
        "ibd_opposing",
        "gwas_family",
        "matched_recheck",
        "partial_retest",
        "rna_proxy",
        "oral_parts_test",
        "gingiva_parts",
        "gingiva_bulk",
        "oral_sets",
    ]:
        tables[k] = load(k)
    tables["CpG_concordance"] = load("gingiva_methylation").query("q<0.05")
    tables["CA2_colocalization"] = load("genes80").query('gene=="CA2"')
    with pd.ExcelWriter(H / "F6_tables.xlsx", engine="openpyxl") as f:
        for k, d in tables.items():
            assert not set(d.columns) & {"donor", "sample", "sid"}
            d.to_excel(f, index=False, sheet_name=k)
            w = f.sheets[k]
            w.freeze_panes = "B2"
            w.auto_filter.ref = w.dimensions
            for j, c in enumerate(d.columns):
                w.column_dimensions[get_column_letter(j + 1)].width = min(
                    42, max(12, len(c) + 2, d[c].astype(str).str.len().max() + 1)
                )
    print("ok", len(tables))


if __name__ == "__main__":
    check()
    workbook()
