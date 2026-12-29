"""Count IBDome v1.0.1 participants with concurrent measurements, without exporting identifiers.

Run with python3 ibdome_pairs.py [--db /path/to/ibdome_v1.0.1.sqlite].
A participant can contribute to multiple rows but only once to each row. Every
combination must occur on one recorded date in the same subject. Pathology
requires exact equality of the recorded RNA and pathology tissue labels, which
does not by itself imply the same biopsy. 'any' accepts a nonmissing score on
either recorded scale. Disease-specific rows use Naini-Cortina and SES-CD for
CD, Riley and UCEIS for UC. 'strict' also requires matching biopsy/resection
procedure, one RNA sample and one pathology sample per matched site, one serum
sample per date, and a disease-specific pathology score. Multiple sites and
dates can still occur for a person. The table is for feasibility, not analytic
eligibility. No treatment, abundance, batch or covariate thresholds are applied.
"""

import argparse
import csv
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = {
    "Crohn's disease": "CD",
    "Ulcerative colitis": "UC",
    "non-IBD": "non_IBD",
    "Indeterminate colitis": "indeterminate",
    None: "missing",
}
INDEX = {"CD": 0, "UC": 1}


def source():
    with (HERE.parent / "assay_comparisons/protein/files.tsv").open() as f:
        (entry,) = (
            row
            for row in csv.DictReader(f, delimiter="\t")
            if row["name"] == "ibdome_v1.0.1.sqlite"
        )
    return Path(entry["path"])


def count(db):
    # Read-only lookups by indexed sample_id avoid materializing the RNA matrix.
    visits = defaultdict(lambda: defaultdict(list))
    diagnosis = {}
    for sid, person, day, dx, assay, site, proc in db.execute("""
            SELECT sample_id,subject_id,date,disease,sample_type,tissue,sampling_procedure
            FROM samples JOIN subjects USING(subject_id)
            WHERE sample_type IN ('RNA-seq','histopathology','endoscopy','Olink','16S')"""):
        diagnosis[person] = LABELS[dx]
        visits[person, day][assay].append((sid, site, proc))
    # Verify assay-level observations rather than relying on sample registration.
    serum = {
        s for (s,) in db.execute("SELECT DISTINCT sample_id FROM data_olink WHERE abs(NPX)<1e308")
    }
    stool = {s for (s,) in db.execute("SELECT DISTINCT sample_id FROM data_16s WHERE raw_counts>0")}
    histo = {
        s: (n, r)
        for s, n, r in db.execute(
            "SELECT sample_id,modified_naini_cortina_score,modified_riley_score FROM data_histopathology"
        )
    }
    endo = {
        s: (a, b) for s, a, b in db.execute("SELECT sample_id,SES_CD,UCEIS FROM data_endoscopy")
    }
    rna = {
        s
        for (s,) in db.execute("""
        SELECT s.sample_id FROM samples s WHERE s.sample_type='RNA-seq'
        AND EXISTS (SELECT 1 FROM data_rnaseq r WHERE r.sample_id=s.sample_id
                    AND r.raw_counts>0 AND r.tpm>0)""")
    }
    counts = defaultdict(set)
    for (person, day), v in visits.items():

        def add(label, cond):
            if cond:
                counts[label].add(person)
            else:
                counts.setdefault(label, set())

        disease_index = INDEX.get(diagnosis[person])

        def scored(vals, specific=False):
            if specific:
                return disease_index is not None and vals[disease_index] is not None
            return any(x is not None for x in vals)

        p = [s for s, _, proc in v["Olink"] if s in serum and proc == "serum"]
        r = [(s, t, k) for s, t, k in v["RNA-seq"] if s in rna and t]
        m = any(s in stool and proc == "stool" for s, _, proc in v["16S"])
        e = [endo[s] for s, _, _ in v["endoscopy"] if s in endo]
        any_e = any(scored(x) for x in e)
        dx_e = any(scored(x, True) for x in e)
        add("Olink", p)
        add("RNA", r)
        add("16S", m)
        add("Olink+16S", p and m)
        add("RNA+16S", r and m)
        add("Olink+endoscopy_any", p and any_e)
        add("Olink+endoscopy_dx_CD_UC", p and dx_e)
        if not (p and r):
            continue
        by_site = Counter(t for _, t, _ in v["RNA-seq"])
        path_site = Counter(t for _, t, _ in v["histopathology"])
        h = hd = strict = False
        for _, site, proc in r:
            for s, t, k in v["histopathology"]:
                if t != site or s not in histo:
                    continue
                h |= scored(histo[s])
                hd |= scored(histo[s], True)
                strict |= (
                    scored(histo[s], True)
                    and k == proc
                    and k in ("biopsy", "resection")
                    and by_site[t] == path_site[t] == len(v["Olink"]) == 1
                )
        add("RNA+Olink", True)
        add("RNA+Olink+pathology_any", h)
        add("RNA+Olink+endoscopy_any", any_e)
        add("RNA+Olink+pathology_any+endoscopy_any", h and any_e)
        add("RNA+Olink+16S", m)
        add("RNA+Olink+pathology_any+16S", h and m)
        add("RNA+Olink+pathology_any+endoscopy_any+16S", h and any_e and m)
        add("RNA+Olink+pathology_dx_CD_UC", hd)
        add("RNA+Olink+endoscopy_dx_CD_UC", dx_e)
        add("RNA+Olink+pathology_dx+endoscopy_dx_CD_UC", hd and dx_e)
        add("RNA+Olink+pathology_strict_CD_UC", strict)
        add("RNA+Olink+pathology_strict+endoscopy_dx_CD_UC", strict and dx_e)
    rows = []
    for name, people in counts.items():
        c = Counter(diagnosis[i] for i in people)
        rows.append(
            [
                name,
                len(people),
                *(c[k] for k in LABELS.values()),
                c["CD"] + c["UC"],
                c["CD"] + c["UC"] + c["non_IBD"],
            ]
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path)
    args = parser.parse_args()
    path = (args.db or source()).resolve(strict=True)
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        db.execute("PRAGMA temp_store=MEMORY")
        rows = count(db)
    with (HERE / "ibdome_pairs.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "same_person_same_date",
                "unique_people",
                *LABELS.values(),
                "CD_or_UC",
                "CD_UC_or_non_IBD",
            ]
        )
        w.writerows(rows)
