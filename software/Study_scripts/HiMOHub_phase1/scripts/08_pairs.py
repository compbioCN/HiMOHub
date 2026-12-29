"""Auditable paired clinical sample index, restricted to three public studies.
Read accession, treatment, outcome and expression column labels from source files.
Subsets are defined before expression QC and never pooled across endpoints.
"""

from collections import Counter, defaultdict
import csv, gzip, math, hashlib, re
from pathlib import Path

T = Path(__file__).resolve().parents[1] / "tables"
UC = "GEO/GSE92415"
RA = "GEO/GSE198520"
PS = "ArrayExpress/E-MTAB-14509"
with (T / "manifest.tsv").open() as src:
    files = {
        (r["projects"], r["name"]): r
        for r in csv.DictReader(src, delimiter="\t")
        if r["projects"] in (UC, RA, PS)
    }


def opened(k):
    p = Path(files[k]["path"])
    assert p.stat().st_size == int(files[k]["expected_bytes"]), k
    return (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8-sig", newline="")


def matrix(k, reader):
    head = next(reader)
    # ArrayExpress count tables omit a header cell for the gene-name column.
    labels = head if k[0] == PS else head[1:]
    assert len(labels) == len(set(labels))
    columns = {col: i for i, col in enumerate(labels, 2)}
    rows = 0
    for data in reader:
        if data and data[0] == "!series_matrix_table_end":
            break
        if not data:
            continue
        assert len(data) == len(labels) + 1, (k, rows, len(data))
        rows += 1
    assert rows > 0
    print(k, "feature rows", rows, "sample columns", len(labels))
    return columns


def geo_series(k):
    attrs = []
    with opened(k) as f:
        rd = csv.reader(f, delimiter="\t")
        for row in rd:
            if not row:
                continue
            rk = row[0]
            if rk == "!Sample_geo_accession":
                gsm = row[1:]
            elif rk == "!Sample_title":
                title = row[1:]
            elif rk == "!Sample_characteristics_ch1":
                attrs.append(row[1:])
            elif rk == "!series_matrix_table_begin":
                if k[0] == UC:
                    cols = matrix(k, rd)
                else:
                    cols = dict.fromkeys(next(rd)[1:])
                break
        else:
            raise ValueError(k)
    assert list(cols) == gsm and len(title) == len(gsm) == len(set(gsm))
    assert all(len(a) == len(gsm) for a in attrs)
    return [
        (sid, t, dict(v.split(": ", 1) for v in s if ": " in v))
        for sid, t, s in zip(gsm, title, zip(*attrs))
    ], cols


groups = defaultdict(dict)


def append(
    k,
    meta,
    subject,
    sid,
    columns,
    col,
    tissue,
    time,
    tx,
    response="",
    raw="",
    endpoint="",
    pasi="",
    mayo="",
    das28="",
):
    project, name = k
    assert subject and sid and tx and col in columns
    key = "s_" + hashlib.sha256((project + "\n" + subject).encode()).hexdigest()[:24]
    slot = (tissue, time)
    assert slot not in groups[project, key], (k, slot)
    groups[project, key][slot] = dict(
        project=project,
        subject_key=key,
        sample_id=sid,
        file_id=files[k]["file_id"],
        meta_file_id=files[meta]["file_id"],
        matrix_file=name,
        matrix_column=col,
        data_col_1based=columns[col],
        tissue=tissue,
        time=time,
        time_unit="phase" if project == RA else "week",
        treatment=tx,
        response=response,
        response_raw=raw,
        endpoint=endpoint,
        pasi=pasi,
        mayo=mayo,
        das28=das28,
    )


def numeric(v):
    try:
        return v if math.isfinite(float(v)) else ""
    except (TypeError, ValueError):
        return ""


def uc():
    k = UC, "GSE92415_series_matrix.txt.gz"
    s, cols = geo_series(k)
    assert len(s) == 183
    for sid, _, d in s:
        if d["disease"] == "Healthy":
            continue
        assert d["tissue"] == "colon mucosa"
        y = d["wk6response"]
        append(
            k,
            k,
            d["subject"],
            sid,
            cols,
            sid,
            "colon_mucosa",
            d["visit"].removeprefix("Week "),
            d["treatment"].lower(),
            {"Yes": "responder", "No": "non_responder"}[y],
            y,
            "wk6response",
            mayo=numeric(d.get("mayo score")),
        )


def ra():
    meta = RA, "GSE198520_series_matrix.txt.gz"
    k = RA, "GSE198520_Raw_gene_count_matrix.txt.gz"
    s, _ = geo_series(meta)
    with opened(k) as f:
        cols = matrix(k, csv.reader(f, delimiter="\t"))
    assert Counter(x.removesuffix("_bx") for x in cols) == Counter(t for _, t, _ in s)
    for sid, t, d in s:
        pid, phase = t.rsplit("_", 1)
        assert phase == d["timepoint"].lower()
        y = d["status"]
        append(
            k,
            meta,
            pid,
            sid,
            cols,
            t + "_bx",
            "synovium",
            phase,
            d["biologic"].lower(),
            {
                "Responder": "responder",
                "Mod-Responder": "moderate",
                "Non-Responder": "non_responder",
            }[y],
            y,
            "status",
            das28=numeric(d.get("das28 score")),
        )


def ps():
    meta = PS, "E-MTAB-14509.sdrf.txt"
    cols = {}
    for k in files:
        if k[0] == PS and "_raw_counts_" in k[1]:
            with opened(k) as f:
                cols[k] = matrix(k, csv.reader(f, delimiter="\t"))
    with opened(meta) as f:
        # Last "Derived Array Data File" and "Unit[time unit]" are count-table name and visit units.
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 994
    for r in rows:
        k = PS, r["Derived Array Data File"]
        sid = r["Source Name"]
        assert sid in cols[k] and r["Unit[time unit]"] == "week"
        tissue = r["Characteristics[organism part]"]
        t = r["Factor Value[time]"]
        if tissue not in ("Lesional Skin", "Whole Blood") or t not in ("0", "1", "12"):
            continue
        pasi = numeric(r["Characteristics[psoriasis area severity index (pasi)]"])
        if not pasi:
            continue
        append(
            k,
            meta,
            r["Characteristics[individual]"],
            sid,
            cols[k],
            sid,
            tissue.lower().replace(" ", "_"),
            t,
            r["Characteristics[drug]"].lower(),
            endpoint="PASI",
            pasi=pasi,
        )


def save(name, values):
    with (T / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(values[0]), lineterminator="\n", delimiter="\t")
        w.writeheader()
        w.writerows(values)


def main():
    uc()
    ra()
    ps()
    required = {
        UC: [("colon_mucosa", q) for q in ["0", "6"]],
        RA: [("synovium", q) for q in ["pre", "post"]],
        PS: [(u, t) for t in ["0", "1", "12"] for u in ["lesional_skin", "whole_blood"]],
    }
    visits = []
    counts = defaultdict(Counter)
    for (project, key), slots in sorted(groups.items()):
        if set(required[project]) != set(slots):
            continue
        a = [slots[s] for s in required[project]]
        assert len({(r["treatment"], r["response"]) for r in a}) == 1
        if project == PS:
            assert all(
                float(slots["lesional_skin", t]["pasi"]) == float(slots["whole_blood", t]["pasi"])
                for t in ("0", "1", "12")
            )
        visits.extend(a)
        counts[project, a[0]["treatment"]][a[0]["response"]] += 1
    assert (
        len(visits)
        == len({(r["project"], r["sample_id"]) for r in visits})
        == len({(r["file_id"], r["data_col_1based"]) for r in visits})
        == 582
    )
    assert {k: sum(c.values()) for k, c in counts.items()} == {
        (UC, "golimumab"): 42,
        (UC, "placebo"): 23,
        (RA, "certolizumab"): 27,
        (RA, "etanercept"): 19,
        (PS, "adalimumab"): 28,
        (PS, "ustekinumab"): 32,
    }
    result = []
    for (p, t), c in sorted(counts.items()):
        n = sum(c.values())
        result.append(
            dict(
                project=p,
                treatment=t,
                n_subjects=n,
                n_samples=n * len(required[p]),
                n_responder=c["responder"] if p != PS else "",
                n_moderate=c["moderate"] if p == RA else "",
                n_non_responder=c["non_responder"] if p != PS else "",
                endpoint={UC: "wk6response", RA: "status", PS: "PASI"}[p],
            )
        )
    save("paired_visits.tsv", visits)
    save("paired_counts.tsv", result)
    print(
        "visits",
        len(visits),
        "complete sets",
        [(p, sum(sum(c.values()) for (q, t), c in counts.items() if p == q)) for p in (UC, RA, PS)],
    )


if __name__ == "__main__":
    main()
