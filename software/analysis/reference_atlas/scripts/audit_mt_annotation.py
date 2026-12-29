"""Read the frozen reference atlas and export a separate QC and annotation audit."""

from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "report"
GEO = "9d8318c46b29c1dfa4cf"
CXG = "2096f8ec31e24d5a63d7"


def table(name):
    return pd.read_csv(ROOT / name, sep="\t", keep_default_na=False)


def decode(obs, key, sl):
    return obs[key + "/categories"].asstr()[:][obs[key + "/codes"][sl]]


def rescue(obs, units):
    """Recover missing mitochondrial counts from the matched GEO matrix."""
    matrix = ROOT / units.loc[GEO, "matrix"]
    genes = table(matrix.with_name("genes.tsv")).gene
    mt = genes.str.fullmatch(r"MT\.(?:ND[1-6]|ND4L|CO[123]|ATP[68]|CYB|RNR[12])")
    assert mt.sum() == 11 and genes[mt].is_unique
    x = sparse.load_npz(matrix).tocsr()
    count = x[:, mt.to_numpy()].sum(axis=1).A1
    total = x.sum(axis=1).A1
    links = table("meta/extra_links.tsv.gz").query("unit == @GEO")
    assert (links.winner == CXG).all() and links.pos.is_unique and links.j.is_unique
    hashes = [np.load(ROOT / "core/units" / key / "simple2.npz")["h"] for key in (GEO, CXG)]
    assert np.array_equal(hashes[0][links.pos], hashes[1][links.j])
    frames = []
    for key in (GEO, CXG):
        unit = units.loc[key]
        sl = slice(unit.start, unit.stop)
        source = obs["source_index"][sl]
        pos = source if key == GEO else links.set_index("j").loc[source, "pos"].to_numpy()
        assert np.all(decode(obs, "modality", sl) == "nucleus")
        assert np.all(obs["mt"][sl] == 0)
        if key == GEO:
            assert np.array_equal(total[pos], obs["total"][sl])
        frames.append(
            pd.DataFrame(
                dict(
                    atlas_id=obs["_index"].asstr()[sl],
                    unit=key,
                    source_index=source,
                    geo_index=pos,
                    group=decode(obs, "reference_class", sl),
                    cluster=decode(obs, "cluster", sl),
                    mt_counts_geo=count[pos],
                    total_counts_geo=total[pos],
                    mt_fraction_geo=count[pos] / total[pos],
                    above_5pct=count[pos] * 20 > total[pos],
                )
            )
        )
    result = pd.concat(frames, ignore_index=True)
    assert result.atlas_id.is_unique and np.array_equal(
        np.sort(result.geo_index), np.arange(len(total))
    )
    assert (
        result.group == table(matrix.with_name("obs.tsv.gz")).arm.to_numpy()[result.geo_index]
    ).all()
    return result


def summarize(obs, units, mt_review):
    units = units.join(table("core/atlas.tsv").set_index("unit")[["has_mt"]])
    missing = units.loc[~units.has_mt, ["project", "scale", "n"]].copy()
    missing["audit"] = "Unavailable"
    missing.loc[[CXG, GEO], "audit"] = "Recomputed from GSE118257"
    missing["over_5pct"] = mt_review.groupby("unit").above_5pct.sum().astype("Int64")
    kinds = table("release/clusters.tsv").set_index("cluster").kind
    kinds.loc["Other.00"] = "unresolved_lineage"
    keys = obs["cluster/categories"].asstr()[:]
    # The H5AD reserves .00 levels even for lineages with zero such profiles.
    assert all(k.endswith(".00") for k in set(keys) - set(kinds.index))
    kind_map = kinds.reindex(keys, fill_value="unresolved_pool").map(
        {
            "named_cluster": 0,
            "provisional_cluster": 1,
            "unresolved_pool": 2,
            "unresolved_lineage": 3,
        }
    )
    assert not kind_map.isna().any()
    mode_map = obs["modality/categories"].asstr()[:]
    rows = []
    for key, unit in units.iterrows():
        sl = slice(unit.start, unit.stop)
        mode = obs["modality/codes"][sl]
        kind = kind_map.to_numpy()[obs["cluster/codes"][sl]]
        mt = obs["mt"][sl]
        assert len(mt) == unit.n and (unit.has_mt or not mt.any())
        for code in np.unique(mode):
            group = mode == code
            m = mode_map[code]
            assert m in ("cell", "nucleus")
            assert np.all(mt[group] <= (0.05 if m == "nucleus" else 0.20))
            n = group.sum()
            review = key in (GEO, CXG)
            original = n if unit.has_mt else 0
            recovered = n if review else 0
            flag = int(missing.at[key, "over_5pct"]) if review else 0
            rows.append(
                [
                    unit.project,
                    m,
                    n,
                    *np.bincount(kind[group], minlength=4),
                    original,
                    recovered,
                    flag,
                    n - original - recovered,
                ]
            )
    df = pd.DataFrame(
        rows,
        columns=[
            "Project",
            "Mode",
            "Profiles",
            "Named subtype",
            "Provisional cluster",
            "Lineage only (.00)",
            "Unresolved lineage",
            "MT available originally",
            "MT recovered",
            "Above cutoff after recovery",
            "MT unavailable",
        ],
    )
    by_project = df.groupby(["Project", "Mode"]).sum()
    summary = df.drop(columns="Project").groupby("Mode").sum()
    summary.loc["Total"] = summary.sum()
    assert (by_project.iloc[:, 1:5].sum(axis=1) == by_project.Profiles).all()
    assert summary.at["Total", "Profiles"] == len(obs["mt"])
    for frame in (by_project, summary):
        frame["Named subtype (%)"] = frame["Named subtype"] / frame.Profiles
        frame["Unresolved lineage (%)"] = frame["Unresolved lineage"] / frame.Profiles
    return summary.reset_index(), by_project.reset_index(), missing.reset_index()


def main():
    with h5py.File(ROOT / "release/HiMOHub.h5ad", "r") as f:
        units = table("release/units.tsv").set_index("unit")
        reviewed = rescue(f["obs"], units)
        summary, projects, missing = summarize(f["obs"], units, reviewed)
    reviewed.to_csv(OUT / "GSE118257_mt_review.tsv.gz", index=False, sep="\t")
    groups = reviewed.groupby("group").above_5pct.agg(["size", "sum", "mean"]).reset_index()
    groups.columns = ["Group", "Nuclei", "Above 5%", "Above 5% (%)"]
    notes = pd.DataFrame(
        [
            ("Atlas", "reference atlas counts before any re-filtering. The original H5AD is unchanged."),
            ("Projects", "One row per project and assay. Two projects contributed both assays."),
            (
                "Named subtype",
                "High or moderate confidence at cluster level. This measures coverage, not accuracy.",
            ),
            (
                "Provisional cluster",
                "Numbered cluster with a descriptive label and low subtype confidence.",
            ),
            ("Lineage only (.00)", "Broad lineage known. No numbered subtype assigned."),
            ("Unresolved lineage", "Other.00. No broad lineage assigned."),
            (
                "MT available originally",
                "At least two MT- features recognized. Feature coverage can vary.",
            ),
            (
                "MT recovered",
                "GSE118257 counts from 11 MT. genes, including linked CELLxGENE profiles.",
            ),
            (
                "Above cutoff after recovery",
                "Subset of recovered profiles above 5%. Included in the original counts.",
            ),
            ("MT unavailable", "No MT measurement recovered. A stored zero here is uninformative."),
            ("GSE118257", "One record per nucleus. Percentages use the full GEO matrix row sum."),
            (
                "Group",
                "Counts of nuclei by reference_class. No donor-level comparison was performed.",
            ),
            ("Row key", "Use atlas_id to match obs_names. Matrix indices start at zero."),
        ],
        columns=["Field", "Definition"],
    )
    path = OUT / "HiMOHub_QC_annotation_audit.xlsx"
    sheets = {
        "Summary": summary,
        "Projects": projects,
        "MT exceptions": missing,
        "GSE118257": groups,
        "Definitions": notes,
    }
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, data in sheets.items():
            data.to_excel(writer, sheet_name=name, index=False)
            ws = writer.sheets[name]
            ws.freeze_panes = "C2" if name == "Projects" else "B2"
            if name in ("Projects", "MT exceptions"):
                ws.auto_filter.ref = ws.dimensions
            for j, field in enumerate(data.columns, 1):
                width = max(len(field), data[field].astype(str).str.len().max()) + 4
                ws.column_dimensions[get_column_letter(j)].width = max(14, width)
                for entry in ws[get_column_letter(j)]:
                    header = entry.row == 1
                    entry.font = Font(
                        name="Arial", size=11, bold=header, color="FFFFFF" if header else "000000"
                    )
                    if header:
                        entry.fill = PatternFill("solid", fgColor="276D9F")
                    elif entry.data_type == "n":
                        entry.number_format = "0.00%" if field.endswith("(%)") else "#,##0"
    saved = load_workbook(path, read_only=True)
    assert all(saved[k].max_row == len(v) + 1 for k, v in sheets.items())
    saved.close()
    print(summary.to_string(index=False))
    print(groups.to_string(index=False))


if __name__ == "__main__":
    main()
