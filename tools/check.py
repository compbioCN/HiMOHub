"""Verify selected aggregate HiMOHub results using the Python standard library."""
import csv
from collections import Counter
from math import isclose
from pathlib import Path
from statistics import fmean

BASE = Path(__file__).resolve().parents[1] / "software"


def rows(name):
    with (BASE / name).open(encoding="utf-8", newline="") as source:
        yield from csv.DictReader(source, delimiter="\t")


def check(result, message):
    if not result:
        raise ValueError(message)


def atlas():
    studies = list(rows("Reference_mapping/ref51/studies.tsv"))
    classes = list(rows("Reference_mapping/ref51/clusters.tsv"))
    profiles = sum(int(r["named_profiles"]) for r in studies)
    check(len(studies) == 260 and len({s["source_group"] for s in studies}) == 240, "Study register")
    check(sum(int(c["n"]) for c in classes) == profiles == 23_031_807, "Analysis denominator")
    check(len({c["type"] for c in classes}) == 33 and len(classes) == 258, "Class / cluster count")
    print(f"Atlas: {profiles:,} profiles, 33 cell classes, 258 clusters, 260 projects, 240 source groups.")
    catalog = list(rows("Shared_responses/shared_response_figures/core/public/atlas85.tsv"))
    measured = [float(r["tissue_q"]) for r in catalog if r["tissue_q"]]
    check(len(catalog) == 85 and len(measured) == 77 and sum(q < 0.05 for q in measured) == 11,
          "Bulk-tissue screen")
    print("Programs: 85 catalogued, 77 measured in bulk, 11 recurrent.")


def lineage():
    data = [r for r in rows("Program_evidence/donor/source_weights.tsv") if r["subset"] == "All"]
    check(len(data) == len({r["source_id"] for r in data}) == 42, "Source count")
    gap = fmean(float(r["S100_overall"]) - float(r["IFN_overall"]) for r in data)
    check(isclose(gap, 0.188279908, abs_tol=1e-7), "Lineage contrast")
    print(f"Myeloid share: S100 minus IFN = {100 * gap:.1f} percentage points across 42 sources.")


def pairs():
    core = "Shared_responses/shared_response_figures/core/public/"
    design = list(rows(core + "contrast_genes.tsv"))
    eligible = {(r["first"], r["second"]) for r in design if r["eligible"] == "True"}
    check(len(design) == 55 and len(eligible) == 54, "Pair screen")
    tests = list(rows("Validation/reliability/replication.tsv"))
    counts = Counter(r["metric"] for r in tests
                     if (r["first"], r["second"]) in eligible and float(r["q_joint"]) < 0.05)
    check(counts == {"intensity": 42, "bias": 4}, "Pair replication")
    print("Replicated across lineages: intensity 42/54, bias 4/54. BH family: 55 combinations per metric.")
    obs = [r for r in rows(core + "contrast_sources.tsv") if r["split"] == "Held out" and
           (r["first"], r["second"]) == ("PF004", "PF068")]
    check(len(obs) == len({r["block"] for r in obs}) == 13, "Test sources")
    bias = fmean(float(r["bias"]) for r in obs)
    check(isclose(bias, 0.3017688943, abs_tol=1e-7), "Held-out mean")
    print(f"IFN versus ICAM1-associated response: mean bias correlation {bias:.3f} in 13 held-out sources.")
    summary = list(rows("Validation/reliability/test_sources.tsv"))
    raw, matched = (fmean(float(row[k]) for row in summary) for k in ("raw_gap", "matched_gap"))
    check(len(summary) == 13 and round(raw, 3) == 0.117 and round(matched, 3) == 0.032,
          "Agreement matching")
    print(f"Mean coordination gap: {raw:.3f} raw, {matched:.3f} after reliability matching.")


def spatial():
    results = {r["project"]: r for r in rows("Program_evidence/spatial/allocation.tsv") if r["test"] == "pair"}
    ratios = [2 ** float(results[k]["effect"]) for k in ("GSE314158", "GSE283625")]
    check([round(v, 2) for v in ratios] == [3.75, 0.37], "Spatial transcript allocation")
    print(f"S100A8/A9 RNA share (keratin-rich vs CD45-high cells): OR {ratios[0]:.2f} in psoriasis, "
          f"{ratios[1]:.2f} in ulcerative colitis.")


def sites():
    records = [r for r in rows("Validation/regional/regional.tsv")
               if (r["subset"], r["first"], r["second"]) == ("all", "IFN response", "Vascular response")]
    for name, people, percentages in [("IBDome", 33, (79, 55)), ("MSCCR", 213, (83, 55))]:
        selected = {r["score"]: r for r in records if r["study"] == name}
        values = tuple(round(100 * float(selected[metric]["concordance"])) for metric in ("combined", "signed"))
        check(values == percentages and int(selected["combined"]["people"]) == people, name)
        print(f"Regional injury, {name}: {people} participants. Site concordance: intensity {values[0]}%, "
              f"signed bias {values[1]}% (participant-weighted).")


def evaluate():
    counts = []
    for system in ("single", "team", "rules"):
        items = list(rows(f"Benchmark29/predictions/{system}.tsv"))
        check(len(items) == len({i["id"] for i in items}) == 120, "Task register")
        counts.append(sum(int(i["correct"]) for i in items))
    check(counts == [103, 82, 74], "Benchmark scores")
    print(f"Version 29 benchmark, stored executions: single {counts[0]}, team {counts[1]}, rules {counts[2]} of 120.")


if __name__ == "__main__":
    for fn in (atlas, lineage, pairs, spatial, sites, evaluate):
        fn()
