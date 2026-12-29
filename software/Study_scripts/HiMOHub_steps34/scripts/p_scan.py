from base import *
import io, zipfile, openpyxl, itertools, re

d = Path(os.environ["SC_CACHE"]) / "prot"
files = [
    dict(r, code=r["project"].split("/")[-1], p=d / r["id"])
    for r in rows("protein/files.tsv")
    if r["include"] == "1"
]


def select(code, name=""):
    t = [r for r in files if r["code"] == code and name.lower() in r["name"].lower()]
    assert len(t) == 1, (code, name, len(t))
    return t[0]["p"]


def book(p):
    return openpyxl.load_workbook(p.open("rb"), read_only=True, data_only=True)


def excel(p, i=0):
    w = book(p)
    s = w.worksheets[i]
    s.reset_dimensions()
    return list(s.values)


def readgeo(p):
    f = gzip.open(p, "rt", errors="replace")
    meta = {}
    for s in f:
        if s.startswith("!series_matrix_table_begin"):
            break
        if s.startswith("!Sample_"):
            a = next(csv.reader([s], delimiter="\t"))
            meta.setdefault(a[0][8:], []).append(a[1:])
    return meta, f


def scan():
    for r in files:
        t = r["name"]
        p = r["p"]
        k = r["code"]
        if k.startswith(("ST", "MTBLS")) or k.startswith("OMIX0149") or "单细胞" in r["modality"]:
            continue
        try:
            if t.lower().endswith("xlsx"):
                w = book(p)
                print(
                    k,
                    t,
                    "; ".join(f"{s.title} {s.max_row}x{s.max_column}" for s in w.worksheets)[:290],
                )
            elif t.endswith(".zip"):
                with zipfile.ZipFile(p) as a:
                    print(k, "ZIP", len(a.namelist()), " ".join(a.namelist()[:3])[:126])
            elif "series_matrix" in t:
                m, f = readgeo(p)
                print(
                    k,
                    len(m["title"][0]),
                    m["title"][0][0][:40],
                    m["title"][0][-1][:39],
                    str(m["data_processing"][0][0])[:90] if "data_processing" in m else "",
                    next(f, "")[:27].strip(),
                    next(f, "")[:32].strip(),
                )
            elif not t.endswith(("sqlite", "mztab.gz", "rar", "docx")):
                with (gzip.open if t.endswith(".gz") else open)(p, "rt", errors="replace") as f:
                    print(k, t, next(f, "")[:140].strip().replace("\t", " "))
        except Exception as ex:
            print(k, "ERROR", str(ex)[:100])


if __name__ == "__main__":
    scan()
