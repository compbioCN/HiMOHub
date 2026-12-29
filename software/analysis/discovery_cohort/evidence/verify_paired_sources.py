"""Check the first-stage registry and prepare the independent PSORT-R skin subset.

Read-only against the registry and original public files. Writes only local
evidence tables. No expression values are fitted.
"""

import argparse
import gzip
import re
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sqlite3

OUT = Path(__file__).resolve().parent
PS = "ArrayExpress/E-MTAB-14509"
RA = "GEO/GSE198520"
UC = "GEO/GSE92415"
META = "E-MTAB-14509.sdrf.txt"
RAW = "Skin_raw_counts_r.txt"
NORM = "Skin_norm_counts_r.txt"
WEEKS = ("0", "1", "12")


def numeric(s):
    try:
        return math.isfinite(float(s))
    except (TypeError, ValueError):
        return False


def save(name, fields, rows):
    path = OUT / name
    tmp = path.with_suffix(".new")
    with tmp.open("w", encoding="utf-8", newline="") as dest:
        w = csv.DictWriter(dest, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def subject_key(s):
    return "s_" + hashlib.sha256((PS + "\n" + s).encode()).hexdigest()[:24]


def replication(db):
    files = {r["name"]: r for r in db.execute("select * from manifest where projects=?", (PS,))}

    def source(name):
        p = Path(files[name]["path"])
        assert p.is_file() and p.stat().st_size == files[name]["expected_bytes"]
        return p.open("rt", encoding="utf-8-sig", newline="")

    with source(META) as f:
        rd = csv.reader(f, delimiter="\t")
        head = next(rd)
        # MAGE-TAB permits duplicate headings. Fatally reject changed indices.
        out_files = [i for i, col in enumerate(head) if col == "Derived Array Data File"]
        assert len(out_files) == 2
        rawrows = [row for row in rd if row]
    rows = []
    for line in rawrows:
        assert len(line) == len(head)
        row = dict(zip(head, line))
        row["raw"], row["norm"] = line[out_files[-1]], line[out_files[0]]
        assert row["Unit[time unit]"] == "week"
        assert row["raw"].replace("_raw_", "_norm_") == row["norm"]
        assert row["Source Name"] == row["Assay Name"] and row["Source Name"]
        assert row["Characteristics[individual]"].strip()
        rows.append(row)
    assert len({r["Source Name"] for r in rows}) == len(rows) == 994
    cohorts = {}
    for s in ("d", "r"):
        cohorts[s] = {
            r["Characteristics[individual]"] for r in rows if r["raw"].endswith("_" + s + ".txt")
        }
    assert (
        len(cohorts["r"]) == 57
        and len(cohorts["d"]) == 89
        and cohorts["r"].isdisjoint(cohorts["d"])
    )
    assert set(
        x[0]
        for x in db.execute("select distinct subject_key from paired_visits where project=?", (PS,))
    ) <= {subject_key(x) for x in cohorts["d"]}
    cols = {}
    coverage = []
    for label in sorted({r["raw"] for r in rows} | {r["norm"] for r in rows}):
        with source(label) as f:
            rd = csv.reader(f, delimiter="\t")
            header = next(rd)
            # Count-table headers omit the first column, containing the gene ID.
            assert len(header) == len(set(header)) and all(header)
            assert len(next(rd)) == len(header) + 1
        cols[label] = {v: j for j, v in enumerate(header, 2)}
        ids = {r["Source Name"] for r in rows if label in (r["raw"], r["norm"])}
        assert ids <= set(header)
        if "_norm_" in label:
            assert set(header) == ids
        coverage.append(
            dict(
                matrix_file=label,
                n_columns=len(header),
                n_sdrf_mapped=len(ids),
                n_unmapped=len(set(header) - ids),
                n_distinct_subjects=len(
                    {r["Characteristics[individual]"] for r in rows if r["Source Name"] in ids}
                ),
            )
        )
    groups = defaultdict(list)
    for r in rows:
        if r["raw"] == RAW:
            groups[subject_key(r["Characteristics[individual]"])].append(r)
    assert len(groups) == 57
    selected, excluded = [], []
    arm = Counter()
    for pid, records in sorted(groups.items()):
        eligible = [r for r in records if r["Characteristics[organism part]"] == "Lesional Skin"]
        drugs = set(r["Characteristics[drug]"].lower() for r in records)
        by_week = {r["Factor Value[time]"]: r for r in eligible}
        reasons = []
        if len(eligible) != len(by_week):
            reasons.append("duplicate_lesion_visit")
        if len(drugs) != 1 or not drugs <= {"adalimumab", "ustekinumab"}:
            reasons.append("drug_inconsistent_or_unknown")
        for t in WEEKS:
            if t not in by_week:
                reasons.append("missing_lesion_week_" + t)
            else:
                score = by_week[t]["Characteristics[psoriasis area severity index (pasi)]"]
                if not numeric(score) or not 0 <= float(score) <= 72:
                    reasons.append("missing_or_invalid_PASI_week_" + t)
        if reasons:
            excluded.append(
                dict(
                    subject_key=pid,
                    treatment="|".join(sorted(drugs)),
                    n_lesional_visits=len(eligible),
                    reason="|".join(reasons),
                )
            )
            continue
        tx = next(iter(drugs))
        arm[tx] += 1
        for t in WEEKS:
            r = by_week[t]
            sid = r["Source Name"]
            assert sid in cols[RAW] and sid in cols[NORM]
            selected.append(
                dict(
                    project=PS,
                    subject_key=pid,
                    sample_id=sid,
                    file_id=files[RAW]["file_id"],
                    meta_file_id=files[META]["file_id"],
                    matrix_file=RAW,
                    matrix_column=sid,
                    data_col_1based=cols[RAW][sid],
                    tissue="lesional_skin",
                    time=t,
                    time_unit="week",
                    treatment=tx,
                    response="",
                    response_raw="",
                    endpoint="PASI",
                    pasi=r["Characteristics[psoriasis area severity index (pasi)]"],
                    mayo="",
                    das28="",
                )
            )
    assert (
        len(selected)
        == len(set(x["sample_id"] for x in selected))
        == len(set(x["data_col_1based"] for x in selected))
        == 153
    )
    assert arm == {"adalimumab": 24, "ustekinumab": 27}
    assert len(excluded) + sum(arm.values()) == len(groups)
    schema = [c[1] for c in db.execute("PRAGMA table_info(paired_visits)")]
    assert schema == list(selected[0])
    save("replication_visits.tsv", schema, selected)
    save(
        "replication_exclusions.tsv",
        ["subject_key", "treatment", "n_lesional_visits", "reason"],
        excluded,
    )
    save("psort_file_coverage.tsv", list(coverage[0]), coverage)
    print("PSORT-R", dict(arm), len(selected), "columns", Counter(r["reason"] for r in excluded))


def geo(db):
    ra = defaultdict(dict)
    uc = defaultdict(dict)
    sql = """SELECT g.project, g.donor_id, g.characteristics_json, p.subject_key, p.time FROM geo_samples g
             LEFT JOIN paired_visits p USING(project,sample_id) WHERE g.project IN (?,?)"""
    for z in db.execute(sql, (UC, RA)):
        d = dict(s.split(": ", 1) for s in json.loads(z["characteristics_json"]) if ": " in s)
        if z["project"] == RA:
            assert z["subject_key"] and d["timepoint"].lower() == z["time"]
            assert z["time"] not in ra[z["subject_key"]]
            ra[z["subject_key"]][z["time"]] = d
        elif d["disease"] != "Healthy":
            assert z["donor_id"] and d["visit"] not in uc[z["donor_id"]]
            uc[z["donor_id"]][d["visit"]] = d
    site = []
    for person, pair in sorted(ra.items()):
        pre, post = pair["pre"], pair["post"]
        assert all(pre[k] == post[k] for k in ("biologic", "status", "gender", "age"))
        j1, j2 = pre["location of joint biopsy"], post["location of joint biopsy"]
        assert j1 and j2 and not {j1, j2} & {"N/A", "NA"}
        site.append(
            dict(
                subject_key=person,
                same_joint=int(j1 == j2),
                rin_both=int(numeric(pre["rin"]) and numeric(post["rin"])),
            )
        )
    assert len(site) == 46 and sum(x["same_joint"] for x in site) == 43
    assert Counter(tuple(sorted(v)) for v in uc.values()) == {
        ("Week 0", "Week 6"): 65,
        ("Week 0",): 22,
        ("Week 6",): 10,
    }
    for u in uc.values():
        if len(u) == 2:
            assert all(
                u["Week 0"][k] == u["Week 6"][k] for k in ("age", "wk6response", "treatment")
            )
    save("ra_site_checks.tsv", list(site[0]), site)
    print(
        "GSE198520",
        len(site),
        "pairs, same joint",
        sum(x["same_joint"] for x in site),
        "RIN both",
        sum(x["rin_both"] for x in site),
    )
    print("GSE92415", Counter(tuple(sorted(v)) for v in uc.values()))


def uc_batches(db):
    """Parse the common CEL file stem as a sensitivity covariate, not a verified batch."""
    (filename,) = db.execute(
        "SELECT path FROM manifest WHERE projects=? AND name LIKE '%series_matrix%'", (UC,)
    ).fetchone()
    with gzip.open(filename, "rt", encoding="utf-8-sig") as f:
        hdr = {}
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] in ("!Sample_geo_accession", "!Sample_supplementary_file"):
                hdr[row[0]] = row[1:]
    info = {
        r[0]: r[1:]
        for r in db.execute(
            "select sample_id, subject_key, time, treatment from paired_visits where project=?",
            (UC,),
        )
    }
    assert len(hdr["!Sample_geo_accession"]) == len(hdr["!Sample_supplementary_file"]) == 183
    files = {}
    for sid, name in zip(hdr["!Sample_geo_accession"], hdr["!Sample_supplementary_file"]):
        result = re.fullmatch(
            re.escape(sid) + r"_([0-9]+_[0-9]+)\.[A-H][0-9]{2}\.CEL\.gz", name.split("/")[-1]
        )
        assert result and sid not in files
        files[sid] = result.group(1)
    groups = {stem: "stem_" + str(j) for j, stem in enumerate(sorted(set(files.values())), 1)}
    assert len(groups) == 5
    grouped = defaultdict(set)
    subgroup = defaultdict(set)
    out = []
    for sid, stem in sorted(files.items()):
        if sid in info:
            subject, t, drug = info[sid]
            grouped[subject].add(stem)
            subgroup[stem].add((t, drug))
        out.append(dict(sample_id=sid, cel_stem=groups[stem], in_paired=int(sid in info)))
    assert (
        len(grouped) == 65
        and all(len(sides) == 4 for sides in subgroup.values())
        and len(subgroup) == 5
    )
    assert sum(len(v) == 2 for v in grouped.values()) == 48
    save("uc_cel_stems.tsv", list(out[0]), out)
    print("GSE92415", len(groups), "distinct CEL stems, 48 across-stem pairs")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    default = OUT.parents[1] / "source_registry" / "source_registry.sqlite"
    p.add_argument("--source_registry-db", type=Path, default=default)
    args = p.parse_args()
    cx = sqlite3.connect(args.source_registry_db.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    cx.row_factory = sqlite3.Row
    replication(cx)
    geo(cx)
    uc_batches(cx)
    cx.close()
