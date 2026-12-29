from ingest import *
import openpyxl, zipfile


def spreadsheet(r):
    i = r.idx
    name = r.name.lower()
    path = r.path
    if i == 3129 and "03." not in name:
        raise ValueError("metadata")
    if i == 1804 and "12." in name:
        raise ValueError("complex layout")
    if i == 1817 and not ("4." in name or "3." in name):
        raise ValueError("complex layout")
    if i == 1643:
        with gzip.open(path, "rb") as f:
            path = io.BytesIO(f.read(10000000))
    if r.ext == "xls" and i in [672, 1574, 1579]:
        with gzip.open(path, "rt", errors="replace") as h:
            frame = pd.read_csv(h, sep="\t", header=None, dtype=str)
    elif r.ext == "xls":
        file = here / "out" / ("r" + str(i) + "_" + r.file_id[:8] + ".tsv")
        frame = pd.read_csv(file, sep="\t", header=None, dtype=str)
    else:
        book = openpyxl.load_workbook(path, read_only=True, data_only=True)
        sheet = book.worksheets[1 if i in (1756, 1806) else 0]
        sheet.reset_dimensions()
        frame = pd.DataFrame.from_records(sheet.values)
        book.close()
    row = 0
    feat = 0
    first = 1
    last = frame.shape[1]
    effect = False
    sel = []
    if i in (444, 473, 596, 638, 670, 1556, 1559, 1581, 1592, 1643, 1761, 1548, 1613, 1658):
        pass
    elif i == 461:
        first = 7
    elif i == 617:
        first = 4
    elif i in (631, 633):
        first = 2
    elif i == 636:
        first = 2
        last = 8
    elif i in (646, 667):
        sel = [j for j, s in enumerate(frame.iloc[0]) if "fpkm" in str(s).lower()]
    elif i == 654:
        sel = [j for j, s in enumerate(frame.iloc[0]) if "fpkm" in str(s).lower()]
        if not sel:
            sel = [j for j, s in enumerate(frame.iloc[0]) if "tpm" in str(s).lower()]
    elif i == 1597:
        feat = 4
        first = 6
    elif i == 1616:
        first = 7
        last = 8
        effect = True
    elif i == 1804:
        row = 7
        first = 1
        last = 2
        effect = True
    elif i == 1817:
        row = 1
        feat = 1
        first = 4
        last = 5
        effect = True
    elif i == 1820:
        feat = 1
        first = 9
        sel = [j for j, s in enumerate(frame.iloc[0]) if "C21002-" in str(s)]
    elif i == 3128:
        first = 14
        frame.iloc[:, 0] = frame.iloc[:, 0].fillna(frame.iloc[:, 2])
    elif i == 3129:
        feat = 1
        first = 2
    elif i == 1577:
        first = 2
        last = 8
    elif i == 1124:
        row = 1
    elif i == 642:
        first = 3
    elif i == 1527:
        sel = [
            j
            for j, s in enumerate(frame.iloc[0])
            if re.search(r"^JP\w+_S\d+$", str(s)) and not str(s).endswith(".1")
        ]
        if len(sel) < 2:
            raise ValueError("ambiguous normalization")
    elif i == 672:
        sel = [
            j for j, s in enumerate(frame.iloc[0]) if re.fullmatch(r"(?:UC\d+_[LN]|HC\d+)", str(s))
        ]
    elif i in (1574, 1579):
        sel = [
            j
            for j, s in enumerate(frame.iloc[0])
            if "tpm" in str(s).lower() and "avg" not in str(s).lower()
        ]
    else:
        raise ValueError("no recipe")
    if i in (646, 667, 654, 1820, 672, 1574, 1579) and not sel:
        raise ValueError("undefined assay columns")
    fields = sel or list(range(first, last))
    names = frame.iloc[row + 1 :, feat]
    x = num(frame.iloc[row + 1 :, fields])
    mask = np.isfinite(x).sum(axis=0) > 2
    x = x[:, mask]
    fields = np.asarray(fields)[mask]
    if not len(fields):
        raise ValueError("no measured values")
    sheetname = sheet.title if r.ext == "xlsx" else "First worksheet"
    selection = (
        f"{sheetname} | Header row {row + 1}, feature column {feat + 1}, measurements "
        + ",".join(str(j + 1) for j in fields[:16])
    )
    if len(fields) > 16:
        selection += " through " + str(fields[-1] + 1)
    return accept(
        r,
        names,
        x,
        "Reported log fold changes" if effect else "Per-feature means",
        "Submitted log fold changes ranked by absolute value."
        if effect
        else "Finite mean over the selected measurement columns in deposited units. One-based column numbers.",
        selection,
        effect,
    )


if __name__ == "__main__":
    d = files().query(
        "category=='result' and not excluded and ext in ['xlsx','xls'] and idx not in [1836,673,1509,1811,1808,657,1793]"
    )
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda r: job(r, spreadsheet), d.sort_values("expected_bytes").itertuples()))
