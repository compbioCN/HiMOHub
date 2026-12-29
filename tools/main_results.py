"""Check one reported finding per main figure from the current Source Data workbooks."""

import argparse
from contextlib import closing
from math import isclose
from pathlib import Path
from statistics import fmean

from verify_submission import expect, select, verify_files


def rows(book, name):
    """Stream one selected table, retaining the field names in the workbook."""
    values = book[name].iter_rows(values_only=True)
    fields = next(values)
    for row in values:
        if row[0] is not None:
            yield dict(zip(fields, row, strict=True))


def atlas(book):
    classes, clusters = set(), set()
    cells = nuclei = 0
    for row in rows(book, "BC | Named clusters"):
        expect(row["profiles"] == row["cell"] + row["nucleus"], "Cluster totals differ")
        classes.add(row["lineage"])
        clusters.add(row["cluster"])
        cells += row["cell"]
        nuclei += row["nucleus"]
    expect(
        (cells, nuclei, len(classes), len(clusters)) == (18_770_949, 4_260_858, 33, 258),
        "Unexpected atlas composition",
    )
    agreement = {
        r["Query"]: r["Matches"] / r["Profiles"]
        for r in rows(book, "F | Mapping")
        if r["Label"] == "sameType"
    }
    expect(
        (round(100 * agreement["cell"], 1), round(100 * agreement["nucleus"], 1)) == (92.4, 92.2),
        "Internal mapping agreement differs",
    )
    return (
        f"Recounted {cells + nuclei:,} profiles ({cells:,} cells and {nuclei:,} nuclei) "
        f"in {len(classes)} classes and {len(clusters)} named clusters. "
        f"Internal class agreement with the query source withheld from the averages was "
        f"{agreement['cell']:.1%} for cells and {agreement['nucleus']:.1%} for nuclei."
    )


def programs(book):
    tests = list(rows(book, "B | Bulk programs"))
    recurrent = {r["family"] for r in tests if r["direction"] == 1 and r["q"] < 0.05}
    expect((len(tests), len(recurrent)) == (77, 11), "Unexpected bulk recurrence count")
    sites = {"PF004": set(), "PF011": set()}
    for r in rows(book, "B | Bulk contexts"):
        if r["family"] in sites and r["direction"] == 1 and r["q"] < 0.05:
            sites[r["family"]].add((r["dx"], r["site"]))
    expect(
        sites.keys() <= recurrent and all(len(s) == 14 for s in sites.values()),
        "Unexpected IFN or S100 recurrence",
    )
    return (
        f"Recounted {len(recurrent)} recurrent increases among {len(tests)} bulk programs "
        "using reported q < 0.05. IFN and S100 each increased in "
        f"{len(sites['PF004'])} disease–site combinations."
    )


def lineages(book):
    sources = [r for r in rows(book, "CDE source_weights") if r["subset"] == "All"]
    expect(len(sources) == len({r["source_id"] for r in sources}) == 42, "Source count differs")
    control, case = (100 * fmean(r[field] for r in sources) for field in ("gap_ref", "gap_case"))
    expect((round(control, 1), round(case, 1)) == (18.9, 18.7), "Myeloid shares differ")
    return (
        f"Recalculated across {len(sources)} equally weighted sources. The S100 myeloid "
        f"share exceeded IFN by {control:.1f} percentage points in controls and "
        f"{case:.1f} in cases."
    )


def composition(book):
    estimates = {
        r["statistic"]: r["value"]
        for r in rows(book, "D reconstruction")
        if r["mode"] == "main" and r["lineage"] == "Epithelial"
    }
    observed, mixture = estimates["observed"], estimates["mixture"]
    expect((round(observed, 3), round(mixture, 3)) == (0.250, 0.240), "Reconstruction differs")
    return (
        "Extracted the epithelial program rank correlation gap within versus across organs. "
        f"The observed gap was {observed:.3f} and subtype proportions predicted {mixture:.3f}."
    )


def spatial(book):
    increased = {
        r["gene"]
        for r in rows(book, "A and B plotted values")
        if r["skin_fc"] > 1 and r["UC_fc"] > 1
    }
    expect(len(increased) == 11 and {"S100A8", "S100A9"} <= increased, "Protein increases differ")
    data = {r["project"]: r for r in rows(book, "E allocation") if r["test"] == "pair"}
    ratios = []
    for project in ("GSE314158", "GSE283625"):
        r = data[project]
        ratio = 2 ** r["effect"]
        expect(isclose(ratio, r["odds_ratio"], rel_tol=1e-8), f"Odds ratio differs for {project}")
        ratios.append(ratio)
    expect([round(v, 2) for v in ratios] == [3.75, 0.37], "Spatial allocation differs")
    return (
        f"Recounted {len(increased)} plotted proteins increased in both skin and colon, "
        "including S100A8 and S100A9. Converted reported log2 effects to transcript odds ratios "
        "for S100A8/A9 within the "
        f"S100 program (PanCK-high versus CD45-high cells). Psoriatic skin {ratios[0]:.2f}, "
        f"ulcerative colitis colon {ratios[1]:.2f}."
    )


def check_bh(tests, p_field, q_field):
    """Check the full Benjamini–Hochberg family before selecting individual results."""
    ordered = sorted(tests, key=lambda row: row[p_field])
    q = 1.0
    for rank in range(len(ordered), 0, -1):
        row = ordered[rank - 1]
        q = min(q, row[p_field] * len(ordered) / rank)
        expect(
            isclose(q, row[q_field], rel_tol=1e-7, abs_tol=1e-12),
            f"Unexpected {q_field} at rank {rank}",
        )


def coordination(book):
    design = {(r["first"], r["second"]): r["eligible"] for r in rows(book, "AC gene sets")}
    expect(len(design) == 55 and sum(design.values()) == 54, "Unexpected pair eligibility")
    tests = list(rows(book, "AC replication"))
    counts = {}
    for metric in ("intensity", "bias"):
        family = [r for r in tests if r["metric"] == metric]
        expect(
            len(family) == 55 and {(r["first"], r["second"]) for r in family} == set(design),
            f"Incomplete {metric} family",
        )
        # The unmeasurable pair remains in each correction family with P = 1.
        check_bh(family, "p_joint", "q_joint")
        counts[metric] = sum(
            design[r["first"], r["second"]] and r["q_joint"] < 0.05 for r in family
        )
    expect(counts == {"intensity": 42, "bias": 4}, "Replication counts differ")
    return (
        f"Recounted cross-lineage replication among {sum(design.values())} measurable pairs. "
        f"Joint intensity replicated for {counts['intensity']} and relative bias for "
        f"{counts['bias']} (BH q < 0.05 across {len(design)} tests per metric)."
    )


def injury(book):
    tests = list(rows(book, "C site ranking"))
    expect(len(tests) == 132, "Unexpected number of site-ranking tests")
    check_bh(tests, "p", "q")
    data = {
        (r["study"], r["score"]): r
        for r in tests
        if (r["subset"], r["first"], r["second"]) == ("all", "IFN response", "Vascular response")
    }
    results = []
    for name, people, expected in (("IBDome", 33, 79), ("MSCCR", 213, 83)):
        combined = data[name, "combined"]["concordance"]
        signed = data[name, "signed"]["concordance"]
        difference = data[name, "combined_minus_signed"]
        expect(
            (difference["people"], round(100 * combined), round(100 * signed))
            == (people, expected, 55)
            and isclose(combined - signed, difference["concordance"], abs_tol=1e-8)
            and (difference["q"] < 0.05) == (name == "MSCCR"),
            f"Site ranking differs in {name}",
        )
        results.append(
            f"{name} (n = {people}) {combined:.0%} versus {signed:.0%} (difference q = {difference['q']:.3g})"
        )
    return (
        "Extracted participant-weighted concordance with the more injured site for IFN–ICAM1 "
        "intensity versus signed bias. " + ", ".join(results) + "."
    )


CHECKS = {
    "Fig1": atlas,
    "Fig2": programs,
    "Fig3": lineages,
    "Fig4": composition,
    "Fig5": spatial,
    "Fig6": coordination,
    "Fig7": injury,
}


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Requires openpyxl. Checks workbook hashes, recounts or summarizes reported values, "
            "and verifies BH adjustment for Figures 6 and 7. No participant models are refitted."
        ),
    )
    parser.add_argument(
        "--source-data", type=Path, required=True, help="Current Source_Data directory"
    )
    parser.add_argument(
        "--figure", choices=CHECKS, help="Check one figure. The default is all seven."
    )
    args = parser.parse_args()
    try:
        from openpyxl import load_workbook
    except ImportError:
        parser.error("Install openpyxl using python -m pip install -r requirements/checks.txt")
    selected = [row for row in select(args.figure) if row["key"] in CHECKS]
    for row in selected:
        path = args.source_data / row["source_workbook"]
        try:
            verify_files(row, source=args.source_data)
            with closing(
                load_workbook(path, read_only=True, data_only=True, keep_links=False)
            ) as book:
                result = CHECKS[row["key"]](book)
        except (OSError, KeyError, TypeError, ValueError) as error:
            parser.error(f"{path.name} — {error}")
        print(f"{row['key']}  {result}")


if __name__ == "__main__":
    main()
