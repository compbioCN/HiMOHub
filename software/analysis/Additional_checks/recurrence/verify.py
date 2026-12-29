"""Check Fig3.xlsx and its companion SupFig34.xlsx using aggregate fits."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import recurrence


HERE = Path(__file__).resolve().parent
SITE = ["dx", "site"]
EFFECT_KEYS = ["kind", "block", "idx", *SITE]
EFFECT_COLS = ["IFN", "S100", "delta"]
TEST_COLS = ["sources", "positive", "mean", "lo", "hi", "p", "q"]


def check(book, sheet, fit, keys, cols, subset_size=None):
    """Compare unique keys and every reported value, preserving leading zeros."""
    label = f"{Path(book.io).name} / {sheet}"
    frame = book.parse(sheet, dtype={"dx": str, "idx": str})
    checked = frame.merge(fit, on=keys, validate="1:1", suffixes=("_file", "_fit"))
    expected = len(fit) if subset_size is None else subset_size
    if len(checked) != len(frame) or len(frame) != expected:
        raise ValueError(f"{label} matched {len(checked)} of {len(frame)} rows, expected {expected}")
    for column in cols:
        np.testing.assert_allclose(
            checked[column + "_file"], checked[column + "_fit"],
            rtol=2e-7, atol=1e-13, equal_nan=False, err_msg=f"{label} / {column}",
        )
    print(label, len(checked), "rows passed", flush=True)


def cell_recurrence(book):
    cells = recurrence.cells()
    check(book, "A cell recurrence", cells, ["family", "cluster"], ["n_dx", "n_block", "p", "q"])
    fits = pd.read_table(HERE / "all_cell_fits.tsv", dtype={"dx": str})
    assert len(fits) == 14911
    fits["q"] = stats.false_discovery_control(fits.p)
    keys = ["stratum", "block", "dx", "family", "cluster"]
    cols = ["effect", "p", "q", "lo", "hi"]
    selected = cells.loc[cells.q < 0.05, ["family", "cluster", "q"]].rename(
        columns={"q": "recurrence_q"}
    )
    check(book, "A cell models", fits.merge(selected, on=["family", "cluster"]),
          keys, [*cols, "recurrence_q"])
    check(book, "B donor contrasts", fits, keys, cols, subset_size=18)


def largest(frame, keys):
    return frame.sort_values(["size", "idx"], ascending=[False, True]).drop_duplicates(
        [*keys, "block"]
    )


def bulk_recurrence(book):
    bulk = recurrence.bulk()
    check(book, "Bulk recurrence", bulk, ["family"], ["n_dx", "n_system", "n_anatomy", "p", "q"])
    raw = pd.read_table(HERE / "bulk.tsv", dtype={"dx": str, "idx": str})
    fits = largest(raw, ["family", *SITE])
    check(book, "Bulk models", fits, ["family", "block", "idx", *SITE],
          ["effect", "p"], subset_size=1447)
    summaries = []
    for key, group in fits.groupby(["family", *SITE]):
        n = len(group)
        if n < 2:
            continue
        up = np.where(group.effect > 0, group.p / 2, 1 - group.p / 2)
        down = np.where(group.effect < 0, group.p / 2, 1 - group.p / 2)
        p = min(1, 2 * (n - 1) * min(np.sort(up)[1], np.sort(down)[1]))
        summaries.append([*key, n, group.effect.median(), p])
    sites = pd.DataFrame(summaries, columns=["family", *SITE, "n", "median", "p"])
    sites["q"] = stats.false_discovery_control(sites.p)
    cols = ["n", "median", "p", "q"]
    check(book, "Bulk site tests", sites, ["family", *SITE], cols)
    selected = bulk.loc[bulk.q < 0.05, ["family", "q"]].rename(columns={"q": "recurrence_q"})
    check(book, "Bulk median", sites.merge(selected, on="family"), ["family", *SITE],
          [*cols, "recurrence_q"], subset_size=270)


def program_contrasts(book, supplement):
    raw = pd.read_table(HERE / "two_program_fits.tsv", dtype={"dx": str, "idx": str})
    pairs = raw.pivot(index=[*EFFECT_KEYS, "project", "size"], columns="family", values="effect")
    pairs = pairs.dropna().reset_index().rename(columns={"PF004": "IFN", "PF011": "S100"})
    pairs = largest(pairs, ["kind", *SITE])
    pairs["delta"] = pairs.IFN - pairs.S100
    full = pairs[pairs.kind == "Full"]
    check(book, "Bulk all source effects", full, EFFECT_KEYS, EFFECT_COLS)
    check(supplement, "A all source effects", pairs, EFFECT_KEYS, EFFECT_COLS)
    # Both gene sets are displayed for sites with at least nine full-panel sources.
    counts = full.groupby(SITE).size()
    plotted = pairs.merge(counts[counts >= 9].rename("sources"), on=SITE)
    check(supplement, "A plotted effects", plotted, EFFECT_KEYS, EFFECT_COLS)

    summaries = []
    for key, group in pairs.groupby(["kind", *SITE]):
        if len(group) < 3:
            continue
        t = stats.ttest_1samp(group.delta, 0)
        summaries.append([*key, len(group), (group.delta > 0).sum(), group.delta.mean(),
                          *t.confidence_interval(), t.pvalue])
    tests = pd.DataFrame(summaries, columns=["kind", *SITE, *TEST_COLS[:-1]])
    tests["q"] = tests.groupby("kind").p.transform(stats.false_discovery_control)
    # Adjust the full and exclusive test families separately before checking the two books.
    check(supplement, "A tests", tests, ["kind", *SITE], TEST_COLS)
    for sheet in ("Bulk tests", "Bulk full contrasts"):
        check(book, sheet, tests[tests.kind == "Full"], ["kind", *SITE], TEST_COLS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", type=Path, help="Path to Fig3.xlsx beside SupFig34.xlsx")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Checks require assertions. Run without the -O option.")
    companion = args.figure.with_name("SupFig34.xlsx")
    for path in (args.figure, companion):
        if not path.is_file():
            parser.error(f"Missing workbook {path}")
    with pd.ExcelFile(args.figure) as book, pd.ExcelFile(companion) as supplement:
        cell_recurrence(book)
        bulk_recurrence(book)
        program_contrasts(book, supplement)


if __name__ == "__main__":
    main()
