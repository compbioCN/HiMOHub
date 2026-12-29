from shared import *
import openpyxl

for r in rd("source.tsv"):
    g = r["project"].split("GSE")[-1]
    if g not in ["351251", "121212", "199152"] or (tmp / (g + ".tsv.gz")).exists():
        continue
    p = tmp / "sources" / r["file_id"]
    if g == "351251":
        with open(p, "rb") as f:
            book = openpyxl.load_workbook(f, read_only=True)
            rows = [[x[0], *x[3:]] for x in book.active.values]
            book.close()
    else:
        with gzip.open(p, "rt") as f:
            rows = list(csv.reader(f, delimiter="\t"))
    ix = (
        [1] + [j for j, k in enumerate(rows[0]) if k.endswith("_GeneCount")]
        if g == "199152"
        else list(range(len(rows[0])))
    )
    n = Counter(row[ix[0]] for row in rows[1:])
    bad = 0
    with gzip.open(tmp / (g + ".tsv.gz"), "wt") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["feature"] + [rows[0][i] for i in ix[1:]])
        for row in rows[1:]:
            a = row[ix[0]]
            if (
                not a
                or n[a] > 1
                or a in ("NA", "NaN", "null", "---")
                or re.fullmatch("[0-9]+-[A-Za-z]{3}", str(a))
            ):
                bad += 1
                continue
            w.writerow([row[i] for i in ix])
    assert bad == {"351251": 0, "121212": 25, "199152": 101}[g]
