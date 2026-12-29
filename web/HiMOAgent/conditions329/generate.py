"""Rebuild the section-level By condition reference from the frozen S325 audit."""

from collections import defaultdict
from pathlib import Path
from statistics import median
import csv
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "audit325"
GROUP = ("project", "tissue", "platform", "unit", "panel")
GENES = ("S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "MISSING322")
COUNTS = ("n_sections", "n_in_panel", "n_tested", "n_q_lt_05")
MIDS = ("median_detected_fraction", "median_tested_I")


def generate():
    reference = json.loads((SOURCE / "reference.json").read_text())
    groups = defaultdict(lambda: defaultdict(dict))
    for section, row in reference.items():
        assert row["id"] == section and row["condition"] and row["n"] > 0
        assert tuple(r["gene"] for r in row["rows"]) == GENES
        scope = tuple(row[k] for k in GROUP)
        groups[scope][row["condition"]][section] = row
    assert len(groups) == 59 and len(reference) == 698
    out = []
    for scope, conditions in sorted(groups.items()):
        if len(conditions) < 2:
            continue
        example = min(section for data in conditions.values() for section in data)
        for condition, data in sorted(conditions.items()):
            for j, gene in enumerate(GENES):
                detected = []
                spatial = []
                passing = 0
                for row in data.values():
                    marker = row["rows"][j]
                    status = marker["status"]
                    if status == "Not in panel":
                        assert all(
                            marker[k] is None for k in ("positive", "position", "I", "p", "q")
                        )
                        continue
                    n = marker["positive"]
                    assert type(n) is int and 0 <= n <= row["n"]
                    detected.append(n / row["n"])
                    if status == "Not tested":
                        assert all(marker[k] is None for k in ("position", "I", "p", "q"))
                        continue
                    assert status == "Tested" and 1 <= marker["position"] <= row["tested"]
                    assert 0 <= marker["q"] <= 1
                    spatial.append(marker["I"])
                    passing += int(marker["q"] < 0.05)
                assert len(detected) in (0, len(data))
                out.append(
                    dict(
                        zip(GROUP, scope),
                        example_id=example,
                        condition=condition,
                        gene=gene,
                        n_sections=len(data),
                        n_in_panel=len(detected),
                        median_detected_fraction=median(detected) if detected else None,
                        n_tested=len(spatial),
                        median_tested_I=median(spatial) if spatial else None,
                        n_q_lt_05=passing,
                    )
                )
    return out


def verify(rows):
    with (SOURCE / "psoriasis.tsv").open(encoding="utf-8", newline="") as f:
        source = {(r["condition"], r["gene"]): r for r in csv.DictReader(f, delimiter="\t")}
    hits = 0
    for r in rows:
        if r["project"] != "GEO/GSE206391" or not r["condition"].startswith("Psoriasis · "):
            continue
        original = source[(r["condition"], r["gene"])]
        for key in COUNTS + MIDS:
            assert original[key] == ("" if r[key] is None else str(r[key]))
        hits += 1
    assert hits == 16
    strata = {(r["example_id"], r["condition"]): r["n_sections"] for r in rows}
    assert (len(set(key[0] for key in strata)), len(strata), len(rows), sum(strata.values())) == (
        28,
        92,
        736,
        506,
    )
    print(
        "PASS 28 matched groups, 506 sections, 92 condition strata, 736 rows, 16 psoriasis summaries reproduced"
    )
    print(
        "Rows with no panel",
        sum(not r["n_in_panel"] for r in rows),
        "in panel and no tests",
        sum(bool(r["n_in_panel"]) and not r["n_tested"] for r in rows),
        "zero median detection",
        sum(r["median_detected_fraction"] == 0 for r in rows),
        "tested subset",
        sum(0 < r["n_tested"] < r["n_in_panel"] for r in rows),
    )


if __name__ == "__main__":
    rows = generate()
    verify(rows)
    with (HERE / "summary.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    with (HERE / "summary.tsv").open(encoding="utf-8", newline="") as stream:
        check = list(csv.DictReader(stream, delimiter="\t"))
    assert len(check) == len(rows) and all(
        all(loaded[k] == ("" if v is None else str(v)) for k, v in row.items())
        for loaded, row in zip(check, rows)
    )
