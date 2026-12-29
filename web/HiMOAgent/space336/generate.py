"""Freeze spatial facts for chat after independently checking section and paired units."""

from collections import defaultdict
import csv
import hashlib
import json
from math import isclose
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "audit325/reference.json"
UNITS = HERE.parent / "units335/mapping.json"
EXPECTED = HERE.parent / "units335/paired.tsv"
SECTION_MEDIANS = HERE.parent / "conditions329/summary.tsv"
GENES = ("S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "MISSING322")
STATES = ("lesional", "nonlesional")
PROJS = ("GEO/GSE206391", "GEO/GSE202011")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def med(values):
    return median(values) if values else None


def section_values(row, gene):
    (m,) = [r for r in row["rows"] if r["gene"] == gene]
    out = {}
    if m["status"] == "Not in panel":
        require(m["I"] is m["positive"] is None, "Missing panel value")
        return out
    require(type(m["positive"]) is int and 0 <= m["positive"] <= row["n"], "Invalid spot count")
    out["detection"] = m["positive"] / row["n"] * 100
    if m["status"] == "Tested":
        require(
            isinstance(m["I"], (float, int)) and 1 <= m["position"] <= row["tested"], "Invalid test"
        )
        out["moran"] = m["I"]
    else:
        require(m["status"] == "Not tested" and m["I"] is None, "Invalid test status")
    return out


def summary(project, dx, group, rows, gene):
    key = min(group["lesional"])
    record = dict(project=project.split("/")[-1], disease=dx, gene=gene, section=key)
    donors = {s: {unit["donor"] for unit in group[s].values()} for s in STATES}
    pairs = donors["lesional"] & donors["nonlesional"]
    record.update(n_pairs=len(pairs), n_donors=len(set.union(*donors.values())))
    for s in STATES:
        record["n_" + s + "_records"] = len(group[s])
        record["n_" + s + "_donors"] = len(donors[s])
    for metric, unit in [("detection", "pp"), ("moran", "I")]:
        by_state = {}
        for state in STATES:
            all_values = []
            by_donor = defaultdict(list)
            for sid, info in sorted(group[state].items()):
                values = section_values(rows[sid], gene)
                if metric in values:
                    all_values.append(values[metric])
                    by_donor[info["donor"]].append(values[metric])
            record[f"n_{metric}_{state}"] = len(all_values)
            record[f"median_{metric}_{state}"] = med(all_values)
            by_state[state] = {d: median(v) for d, v in by_donor.items()}
        a, b = by_state["lesional"], by_state["nonlesional"]
        diffs = [a[d] - b[d] for d in sorted(a.keys() & b.keys())]
        require(len(diffs) <= len(pairs), "Invalid paired count")
        record["n_" + metric] = len(diffs)
        record["median_delta_" + unit] = med(diffs)
        record[metric + "_up"] = sum(x > 0 for x in diffs)
        record[metric + "_down"] = sum(x < 0 for x in diffs)
        record[metric + "_tied"] = sum(x == 0 for x in diffs)
    return record


def generate():
    audited = json.loads(AUDIT.read_text())
    linked = json.loads(UNITS.read_text())["sections"]
    grouped = defaultdict(lambda: defaultdict(dict))
    for sid, row in audited.items():
        if row["project"] not in PROJS or row["condition"] == "Healthy":
            continue
        unit = linked[sid]
        require(all(unit[k] == row[k] for k in ("project", "tissue", "condition", "n")), sid)
        require(
            unit["tissue"] == "Skin" and row["platform"] == "Visium" and row["unit"] == "spots", sid
        )
        dx, state = row["condition"].split(" · ")
        require(state in STATES and unit["donor"], sid)
        grouped[(row["project"], dx)][state][sid] = unit
    facts = []
    for (project, dx), group in sorted(grouped.items(), reverse=True):
        panels = {audited[sid]["panel"] for obs in group.values() for sid in obs}
        require(len(panels) == 1 and set(group) == set(STATES), dx)
        for gene in GENES:
            facts.append(summary(project, dx, group, audited, gene))
    with EXPECTED.open() as f:
        ref = {
            (v["project"], v["disease"], v["gene"]): v for v in csv.DictReader(f, delimiter="\t")
        }
    with SECTION_MEDIANS.open() as f:
        section_ref = {
            (v["project"], v["condition"], v["gene"]): v
            for v in csv.DictReader(f, delimiter="\t")
            if v["project"] in PROJS and v["condition"] != "Healthy"
        }
    require(len(section_ref) == 80, "Section summary scope")
    require(len(ref) == len(facts) == 40, "Incomplete reference")
    for r in facts:
        for state in STATES:
            record = section_ref.pop(
                ("GEO/" + r["project"], r["disease"] + " · " + state, r["gene"])
            )
            require(int(record["n_sections"]) == r["n_" + state + "_records"], "Section count")
            for metric, column, denom, scale in [
                ("detection", "median_detected_fraction", "n_in_panel", 100),
                ("moran", "median_tested_I", "n_tested", 1),
            ]:
                require(int(record[denom]) == r[f"n_{metric}_{state}"], "Section denominators")
                value = r[f"median_{metric}_{state}"]
                require(
                    (not record[column] and value is None)
                    or (
                        record[column]
                        and value is not None
                        and isclose(float(record[column]) * scale, value, rel_tol=0, abs_tol=1e-12)
                    ),
                    "Section median",
                )
        check = ref.pop(("GEO/" + r["project"], r["disease"], r["gene"]))
        for key, value in check.items():
            if key in ("project", "disease", "gene"):
                continue
            require(
                (not value and r[key] is None)
                or (
                    value
                    and r[key] is not None
                    and isclose(float(value), r[key], rel_tol=0, abs_tol=1e-12)
                ),
                (r["project"], r["disease"], r["gene"], key),
            )
    require(
        sum(r["n_detection"] for r in facts) == 147 and sum(r["n_moran"] for r in facts) == 94,
        "Eligibility",
    )
    return facts


if __name__ == "__main__":
    refs = {
        str(p.relative_to(HERE.parent)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (AUDIT, UNITS, EXPECTED, SECTION_MEDIANS)
    }
    facts = generate()
    path = HERE / "facts.json"
    path.write_text(
        json.dumps(dict(sources=refs, rows=facts), sort_keys=True, separators=(",", ":")) + "\n"
    )
    print(
        "PASS S325 medians, S335 pairs, 5 strata × 8 marker checks",
        hashlib.sha256(path.read_bytes()).hexdigest(),
    )
