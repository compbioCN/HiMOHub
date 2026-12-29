import pathlib, zipfile, io, openpyxl


def wb(p):
    if p.name.endswith("zip"):
        z = zipfile.ZipFile(p)
        b = io.BytesIO(z.read(z.namelist()[0]))
    else:
        b = p
    return openpyxl.load_workbook(b, read_only=True, data_only=True)


if __name__ == "__main__":
    for p in pathlib.Path("sources").glob("*"):
        if p.name.endswith((".xlsx", ".zip")):
            print(p.name, flush=True)
            for s in wb(p).worksheets:
                print(s.title, s.max_row, s.max_column)
                if s.max_row > 50:
                    for row in s.iter_rows(max_row=4, max_col=12, values_only=True):
                        print(row)
