from common import *
from itertools import islice
from concurrent.futures import ThreadPoolExecutor


def assay(row):
    p = row["project"]
    g = gn(p)
    src = work / f"{g}.raw"
    b = bps[p]
    x = headers[b["best_file"]]
    name = row["filename"]
    raw = src.open("rb").read(2)
    if raw == b"PK":
        print(g, "XLSX")
        return
    sep = "\t" if ".csv" not in name else ","
    if name.endswith(".gz"):
        stream = gzip.open(src, "rt", errors="replace")
    else:
        stream = src.open("rt", errors="replace")
    with stream as f:
        if "series_matrix" in name:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
        h = next(f)
        if h.count("\t") > h.count(","):
            sep = "\t"
        data = list(islice(f, 100))
        hd = next(csv.reader([h], delimiter=sep))
        if len(hd) < 3:
            return
        ht = next(csv.reader([data[0]], delimiter=sep))
        if len(hd) + 1 == len(ht):
            hd = [""] + hd
        key = {t.strip(): i + 1 for i, t in enumerate(hd) if t.strip()}
        keys = {
            r["sample_id"]: int(r["data_col_1based"])
            for r in links[p]
            if key.get(r["matrix_column"]) == int(r["data_col_1based"])
        }
        for r in sm[g]:
            for t in (
                [r["sample_id"], r["title"]]
                + ([r["title"].replace("_RNA", "")] if g == 112656 else [])
                + ([r["title"].split(":")[0]] if g == 122616 else [])
                + ([r["title"].split("_")[0]] if g == 157020 else [])
            ):
                if t in key and hd.count(t) == 1:
                    keys[r["sample_id"]] = key[t]
                    break
        vals = []
        for line in csv.reader(data, delimiter=sep):
            for k in list(keys.values())[:20]:
                try:
                    vals.append(float(line[k - 1]))
                except:
                    pass
        vals = [v for v in vals if np.isfinite(v)]
        if not vals:
            print(g, "empty")
            return
        (work / f"{g}.keys").write_text(json.dumps(keys))
        dst = work / f"{g}.gz"
        if raw == b"\x1f\x8b":
            if not dst.exists():
                dst.symlink_to(src.name)
        else:
            with gzip.open(dst, "wb", compresslevel=2) as t:
                t.write(src.read_bytes())
        return dict(
            project=p,
            id=g,
            n=len(keys),
            array=int("series_matrix" in name),
            sep="tab" if sep == "\t" else "csv",
            min=min(vals),
            max=max(vals),
            fraction=round(np.mean([abs(v - round(v)) > 1e-5 for v in vals]), 4),
            ncol=len(hd),
            header_missing=int(len(next(csv.reader([h], delimiter=sep))) != len(hd)),
            feature=ht[0],
            scale=b["best_scale_hint"],
        )


rows = sum((read(x + "_sources.tsv") for x in ["all"] if Path(x + "_sources.tsv").exists()), [])
write("staged.tsv", rows)
sm = {gn(row["project"]): samples(gn(row["project"])) for row in rows}


def safe(row):
    try:
        return assay(row)
    except Exception as e:
        print(row["project"], repr(e), flush=True)


with ThreadPoolExecutor(5) as ex:
    out = list(ex.map(safe, rows))
write("matrix_review.tsv", [r for r in out if r])
