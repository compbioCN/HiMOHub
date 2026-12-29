from inventory import *
from concurrent.futures import ThreadPoolExecutor
import csv, gzip, zipfile, openpyxl, h5py


def inspect(r):
    f = r.path
    k = r.idx
    try:
        if r.ext == "h5ad":
            with h5py.File(f) as h:
                return str(
                    [
                        list(h["var"].keys())[:8],
                        list(h["obs"].keys())[:12],
                        h["X"].attrs.get("shape", getattr(h["X"], "shape", None)),
                    ]
                )
        if r.ext == "zip":
            with zipfile.ZipFile(f) as z:
                return str(
                    [
                        (a.filename[:70], a.file_size)
                        for a in z.infolist()
                        if not a.filename.endswith("/")
                    ][:6]
                )
        if r.ext in ["xls", "xlsx"] and zipfile.is_zipfile(f):
            z = openpyxl.load_workbook(f, read_only=True, data_only=True)
            out = []
            for sh in z.worksheets[:4]:
                row = list(sh.iter_rows(min_row=1, max_row=3, max_col=8, values_only=True))
                out.append(
                    [sh.title, sh.max_row, sh.max_column, str(row[0])[:150], str(row[1])[:65]]
                )
            z.close()
            return str(out)
        with (gzip.open if f.endswith(".gz") else open)(f, "rt", errors="replace") as h:
            ls = []
            for s in h:
                if not s.strip() or s.startswith(("!", "#")):
                    continue
                ls.append(s.strip("\r\n"))
                if len(ls) == 4:
                    break
        if not ls:
            return "no text"
        sep = "\t" if ls[0].count("\t") >= ls[0].count(",") else ","
        rows = list(csv.reader(ls, delimiter=sep))
        hd = rows[0]
        v = rows[1]
        return f"{len(hd)}/{len(v)} " + (",".join(hd[:10])[:129]) + " | " + (",".join(v[:5])[:68])
    except Exception as e:
        return str(e)


if __name__ == "__main__":
    d = files().query('category=="result" and not excluded')
    d = (
        d[
            d.ext.isin(
                "txt tsv tabular xlsx xls processed_matrix results sf csv tab mztab h5ad zip".split()
            )
        ]
        .sort_values("expected_bytes", ascending=False)
        .drop_duplicates(["idx", "ext"])
        .sort_values("idx")
    )
    with ThreadPoolExecutor(5) as p:
        out = list(p.map(inspect, d.itertuples()))
    with open("headers.txt", "w") as f:
        for t, l in zip(d.itertuples(), out):
            print(t.idx, t.ext, l.replace("\n", " ").replace("\r", " ")[:600], file=f)
