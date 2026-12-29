"""Verify the nine figure workbooks against the released aggregate analyses."""
import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CHECKS = {
    "coverage": ("Fig1.xlsx",),
    "recurrence": ("Fig3.xlsx", "SupFig34.xlsx"),
    "lineage_audit": ("EDFig4.xlsx",),
    "tissue": ("SupFig20.xlsx",),
}


def verify_supplementary(directory):
    import numpy as np
    import pandas as pd
    from scipy import stats

    def table(number, sheet, rows):
        book = directory / f"SupFig{number}.xlsx"
        frame = pd.read_excel(book, sheet_name=sheet)
        if len(frame) != rows:
            raise ValueError(f"{book.name} / {sheet} expected {rows} rows, found {len(frame)}")
        return frame

    def close(x, y):
        np.testing.assert_allclose(x, y, rtol=2e-7, atol=1e-14, equal_nan=False)

    def fdr(frame, by=None):
        groups = [frame] if by is None else (g for _, g in frame.groupby(by, dropna=False))
        for group in groups:
            close(stats.false_discovery_control(group.p), group.q)

    src = table(4, "CD_Weights", 129)
    test = table(4, "DE_Test_family", 20)
    fdr(test, "fold")
    contrasts = test.loc[test.contrast == "MonoMac_difference"].set_index(
        ["fold", "analysis"], verify_integrity=True
    )
    groups = src.groupby(["fold", "analysis"])
    assert set(groups.groups) == set(contrasts.index)
    for key, group in groups:
        row = contrasts.loc[key]
        x = group.MonoMac_difference
        t = stats.ttest_1samp(x, 0)
        close([len(x), x.mean(), t.pvalue, *t.confidence_interval()],
              [row.sources, row.estimate, row.p, row.lo, row.hi])
    print("SupFig4.xlsx passed source contrasts, t-tests, intervals and within-fold adjustment.")

    pairs = table(7, "IJK_Pairs", 126)
    test = table(7, "IJK_Skin_tests", 54)
    fdr(test)
    close(pairs.lesion - pairs.reference, pairs.change)
    # Each axis has a pooled skin estimate and two source-specific estimates.
    adjacent = test[test.term == "Adjacent"].set_index(["axis", "source"], verify_integrity=True)
    for axis, group in pairs.groupby("axis"):
        for source, data in [("Skin", group), *group.groupby("source")]:
            row = adjacent.loc[(axis, source)]
            x = data.change
            t = stats.ttest_1samp(x, 0)
            close([len(x), x.mean(), t.pvalue, *t.confidence_interval()],
                  [row.n, row.beta, row.p, row.lo, row.hi])
    print("SupFig7.xlsx passed paired skin contrasts, t-tests, intervals and adjustment.")

    ranks = table(11, "GH_Matched_ranks", 845)
    test = table(11, "GH_Blood_gut", 21)
    fdr(test)
    correlations = test.set_index(["context", "program"], verify_integrity=True)
    assert set(ranks.context) == set(test.context)
    for context, group in ranks.groupby("context"):
        values = {
            program: stats.pearsonr(group["blood_" + program], group["gut_" + program]).statistic
            for program in ("IFN", "S100")
        }
        values["IFN_minus_S100"] = values["IFN"] - values["S100"]
        for program, value in values.items():
            row = correlations.loc[(context, program)]
            close([len(group), value], [row.people, row.estimate])
    print("SupFig11.xlsx passed joint-rank correlations, differences and adjustment.")

    gaps = table(15, "CD_AUROC_gaps", 30)
    test = table(15, "EF_Gap_differences", 20)
    fdr(gaps, "match_remote")
    fdr(test, "match_remote")
    close(gaps.same - gaps.other, gaps.difference)
    differences = gaps.set_index(["study", "match_remote", "panel"], verify_integrity=True).difference
    for row in test.itertuples():
        key = (row.study, row.match_remote)
        close(differences.loc[(*key, row.panel)] - differences.loc[(*key, row.reference)],
              row.difference)
    print("SupFig15.xlsx passed AUROC gaps, differences between gaps and adjustment.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing the Source Data workbooks")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks require assertions. Run without the -O option.")
    directory = args.directory.resolve()
    names = [name for books in CHECKS.values() for name in books]
    names.extend(f"SupFig{n}.xlsx" for n in (4, 7, 11, 15))
    missing = [name for name in names if not (directory / name).is_file()]
    if missing:
        parser.error(f"Missing workbooks in {directory} — " + ", ".join(missing))

    for folder, books in CHECKS.items():
        print("Checking", " and ".join(books), flush=True)
        script = HERE / "Additional_checks" / folder / "verify.py"
        subprocess.run([sys.executable, "-B", script, directory / books[0]], check=True)
    verify_supplementary(directory)
    print(f"All {len(names)} source workbooks passed.")


if __name__ == "__main__":
    main()
