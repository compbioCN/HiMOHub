from ingest import *
import openpyxl, zipfile, tarfile

f = files().query('category=="result" and not excluded')
for r in (
    f.query(
        "idx in [657,673,1509,1540,1549,1566,1602,1756,1793,1806,1808,1811,1670,1741,1697,1758,1747,1830,3125,1832]"
    )
    .drop_duplicates("idx")
    .itertuples()
):
    print("STUDY", r.idx, r.name, flush=True)
    try:
        if r.ext == "xlsx":
            b = openpyxl.load_workbook(r.path, read_only=True, data_only=True)
            print(b.sheetnames[:8])
            ws = b.worksheets[{657: 3, 1806: 1, 1756: 1}.get(r.idx, 0)]
            ws.reset_dimensions()
            for j, s in enumerate(ws.values):
                if j > 90:
                    break
                if sum(t is not None for t in s) < 5:
                    continue
                print(
                    j,
                    len(s),
                    " ".join(str(x)[:18] for x in s[:15]),
                    "|",
                    " ".join(str(x)[:12] for x in s[-5:]),
                )
            b.close()
        elif r.ext == "zip":
            with zipfile.ZipFile(r.path) as z:
                print(z.namelist()[:12])
        elif r.ext == "tar":
            with tarfile.open(r.path, "r|gz" if r.path.endswith(".gz") else "r|") as z:
                print([x.name for x, _ in zip(z, range(4))])
        elif r.idx == 3125:
            a = pd.read_table(r.path)
            print(a.shape, a.count(axis=1)[:5].values)
            print(a.iloc[0, :21].values)
        else:
            print(open(r.path, "rb").read(160))
    except Exception as e:
        print(str(e)[:90])
