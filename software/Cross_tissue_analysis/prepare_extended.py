"""Prepare local chromatin and spatial plot inputs from EDFig5.xlsx and SupFig28.xlsx."""
import argparse
from pathlib import Path


HERE = Path(__file__).resolve().parent / "cross_tissue"


def prepare(directory):
    import pandas as pd

    scores = pd.read_excel(directory / "EDFig5.xlsx", sheet_name="A paired scores").rename(
        columns={"Interferon response": "PF004", "S100 inflammatory response": "PF011"}
    )[["job", "donor", "PF004", "PF011"]]
    assert len(scores) == 20 and scores.donor.nunique() == 10
    assert scores.groupby("donor").job.nunique().eq(2).all()
    assert pd.api.types.is_integer_dtype(scores.donor)
    tables = {HERE / "regulation/atac_scores.tsv": scores.sort_values(["job", "donor"])}

    with pd.ExcelFile(directory / "SupFig28.xlsx") as spatial:
        for name, n, columns in [
            ("RNA_map", 1384, "x y myeloid_neighbors IFN S100"),
            ("IF_map", 1010, "x y CD45 CD68 PanCK"),
            ("units", 126, "study unit group lineage program gap tissue"),
            ("IF_specimens", 62, "project record target near far"),
        ]:
            sample = spatial.parse(name)[columns.split()]
            if len(sample) != n:
                raise ValueError(f"SupFig28.xlsx / {name} expected {n} rows, found {len(sample)}")
            if name == "units":
                assert pd.api.types.is_integer_dtype(sample.unit)
            if name == "IF_specimens":
                assert sample.record.nunique() == 24 and pd.api.types.is_integer_dtype(sample.record)
            tables[HERE / "spatial" / f"{name}.tsv"] = sample

    # Validate both workbooks before replacing any local plotting tables.
    for path, table in tables.items():
        table.to_csv(path, index=False, sep="\t")
    print("Prepared five local plotting tables from EDFig5.xlsx and SupFig28.xlsx.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing the Source Data workbooks")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks require assertions. Run without the -O option.")
    for name in ("EDFig5.xlsx", "SupFig28.xlsx"):
        if not (args.directory / name).is_file():
            parser.error(f"Missing workbook {args.directory / name}")
    prepare(args.directory)


if __name__ == "__main__":
    main()
