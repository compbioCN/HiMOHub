from ingest import *
import zipfile, openpyxl
from concurrent.futures import ThreadPoolExecutor

ix = files().query("category=='result' and not excluded and ext in ['xls','xlsx']")


def inspect(r):
    try:
        f = r.path
        if f.endswith(".gz"):
            with gzip.open(f, "rb") as h:
                f = io.BytesIO(h.read(210000000))
        if not zipfile.is_zipfile(f):
            return
        z = openpyxl.load_workbook(f, read_only=True, data_only=True)
        a = [f"{r.idx} {r.name[:38]} " + "|".join(t.title[:31] for t in z.worksheets[:7])]
        for sh in z.worksheets[:1]:
            sh.reset_dimensions()
            for j, row in enumerate(sh.iter_rows(max_row=13, values_only=True)):
                if sum(t is not None for t in row) < 3:
                    continue
                a.append(
                    f"{j} {len(row)} "
                    + " ".join(str(t)[:13] for t in row[:19])
                    + (" ... " + " ".join(str(t)[:13] for t in row[-3:]) if len(row) > 19 else "")
                )
                if len(a) == 3:
                    break
        z.close()
        (here / "out" / f"x{r.idx}_{r.file_id[:6]}").write_text("\n".join(a))
    except Exception as e:
        print(r.idx, str(e)[:80], flush=True)


with ThreadPoolExecutor(5) as p:
    list(p.map(inspect, ix.sort_values("expected_bytes").itertuples()))
