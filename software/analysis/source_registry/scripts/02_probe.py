"""Non-destructive bounded file probes. Track full CRC/hash evidence separately."""

from pathlib import Path
import os, csv, collections, zipfile, hashlib, io, gzip, json, sys, re, datetime, struct, stat, time, zlib, random
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[1]
td = root / "tables"


def read(fn):
    with (td / fn).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


links = collections.defaultdict(list)
for r in read("links.tsv"):
    links[r["file_id"]].append(r["link_path"])


def out(f, cols):
    w = csv.DictWriter(f, cols.split(), delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    return w


cols = "file_id state actual_bytes check_level detected links_ok links_total notes sha256_local first_sha256 gzip_crc n_columns matrix_rows matrix_cols matrix_entries container_items"


def inspect(x):
    k = x["file_id"]
    p = Path(x["path"])
    n = x["name"].lower()
    exp = int(x["expected_bytes"])
    note = []
    d = dict(file_id=k, state="ok", links_total=len(links[k]), links_ok=0, check_level="none")
    try:
        try:
            S = p.lstat()
        except FileNotFoundError:
            q = p.with_name(".partial")
            d.update(
                state="partial" if q.exists() else "missing",
                actual_bytes=q.stat().st_size if q.exists() else 0,
            )
            return d, None
        d["actual_bytes"] = size = S.st_size
        if not stat.S_ISREG(S.st_mode) or size != exp or size == 0:
            d["state"] = "size_or_type_error"
            return d, None
        for link in links[k]:
            for q in [link, os.path.join(os.path.dirname(link), k[:12] + "_" + x["name"])]:
                try:
                    t = os.readlink(q)
                except OSError:
                    continue
                if os.path.normpath(os.path.join(os.path.dirname(link), t)) == str(p):
                    d["links_ok"] += 1
                    break
        if d["links_ok"] != len(links[k]):
            note.append("view_link")
        full = size <= 1048576
        with p.open("rb") as f:
            buf = f.read() if full else f.read(8192)
            d["first_sha256"] = hashlib.sha256(buf[:8192]).hexdigest()
            d["check_level"] = "read_all" if full else "header"
            if full:
                d["sha256_local"] = hashlib.sha256(buf).hexdigest()
                if x["sha256"] and x["sha256"].lower() != d["sha256_local"]:
                    raise ValueError("source_sha256")
            gz = buf.startswith(b"\x1f\x8b")
            if n.endswith(".gz") and not gz:
                note.append("gz_extension")
            dat = buf
            if gz:
                d["gzip_crc"] = "not_full"
                if not full:
                    f.seek(0)
                with gzip.GzipFile(fileobj=io.BytesIO(buf) if full else f) as g:
                    dat = g.read(8192)
                    if full:
                        nb = len(dat)
                        while nb <= 48 * 1024**2:
                            more = g.read(256 * 1024)
                            if not more:
                                d["gzip_crc"] = "ok"
                                break
                            nb += len(more)
            if not dat:
                raise ValueError("empty_content")
            head = dat[:8192]
            if (
                head.lstrip()
                .lower()
                .startswith(
                    (
                        b"<!doctype html",
                        b"<html",
                        b"<error>",
                        b'<?xml version="1.0" encoding="utf-8"?>\n<error>',
                    )
                )
            ):
                raise ValueError("web_error_page")
            base = n.removesuffix(".gz")
            typ = "binary"
            if head.startswith(b"\x89HDF\r\n\x1a\n"):
                typ = "HDF5"
            elif head.startswith((b"PK\x03\x04", b"PK\x05\x06")):
                typ = "zip"
                if not gz:
                    with zipfile.ZipFile(io.BytesIO(buf) if full else f) as z:
                        d["container_items"] = len(z.filelist)
                        if not z.filelist:
                            note.append("zip_empty")
                        if "xl/workbook.xml" in z.namelist():
                            typ = "xlsx"
                        if (
                            full
                            and sum(c.file_size for c in z.filelist) < 32 * 1024**2
                            and len(z.filelist) < 1000
                        ):
                            if z.testzip():
                                raise ValueError("zip_crc")
                            d["check_level"] = "zip_crc"
            elif head[257:262] == b"ustar":
                typ = "tar"
            elif head.startswith((b"\x26\xfc\x8f\x88", b"\x88\x8f\xfc\x26")):
                typ = "bigwig"
            elif head.startswith((b"\xeb\xf2\x89\x87", b"\x87\x89\xf2\xeb")):
                typ = "bigbed"
            elif head.startswith(b"PAR1"):
                typ = "parquet"
                if not gz:
                    f.seek(-4, 2)
                    if f.read(4) != b"PAR1":
                        raise ValueError("parquet_footer")
            elif head.startswith(b"%%MatrixMarket"):
                typ = "mtx"
                for ln in head.splitlines()[1:]:
                    if ln.strip() and not ln.startswith(b"%"):
                        fields = ln.split()
                        if len(fields) == 3 and all(y.isdigit() for y in fields):
                            d.update(
                                matrix_rows=int(fields[0]),
                                matrix_cols=int(fields[1]),
                                matrix_entries=int(fields[2]),
                            )
                        else:
                            note.append("mtx_dimensions")
                        break
                if not d.get("matrix_rows") or not d.get("matrix_cols"):
                    note.append("mtx_empty_or_unclear")
            elif head.startswith((b"X\n\x00", b"RDX", b"RDA", b"RDB", b"B\n\x00", b"\xfd7zXZ")):
                typ = "R_or_xz"
            elif head.startswith(b"\xd0\xcf\x11\xe0"):
                typ = "xls"
            elif head.startswith(b"\x1f\x8b"):
                typ = "nested_gz"
            elif b"\0" not in head[:512]:
                typ = "text"
                if head.lstrip().startswith((b"{", b"[")):
                    typ = "json_like"
            elif base.endswith(".chp"):
                typ = "CHP"
            d["detected"] = ("gzip+" if gz else "") + typ
            if base.endswith((".h5", ".h5ad", ".loom")) and typ != "HDF5":
                note.append("hdf_extension")
            if base.endswith(".mtx") and typ != "mtx":
                note.append("mtx_extension")
            if base.endswith((".bw", ".bigwig", ".bigbed")) and typ not in ("bigwig", "bigbed"):
                note.append("track_extension")
            if base.endswith(".xlsx") and typ != "xlsx":
                note.append("xlsx_extension")
            if base.endswith(".zip") and typ != "zip":
                note.append("zip_extension")
            if base.endswith(".parquet") and typ != "parquet":
                note.append("parquet_extension")
            if base.endswith(".tar") and typ != "tar":
                note.append("tar_extension")
            if typ == "binary" and base.endswith((".csv", ".txt", ".tsv")):
                note.append("binary_table")
            if typ == "text":
                line = next(
                    (q for q in head.splitlines() if q.strip() and not q.startswith(b"##")), b""
                )
                if line and len(line) < len(head) - 1:
                    d["n_columns"] = max(line.count(b"\t"), line.count(b",")) + 1
            if x["source"] == "GWAS Catalog":
                lines = [
                    v.decode("utf-8", "replace")
                    for v in head.splitlines()
                    if v and not v.startswith(b"##")
                ]
                h = lines[0].split("\t") if lines else []
                h0 = {s.lower().lstrip("#") for s in h}
                flags = [
                    v
                    for v in [
                        "chromosome",
                        "base_pair_location",
                        "effect_allele",
                        "other_allele",
                        "p_value",
                    ]
                    if v not in h0
                ]
                if flags:
                    note.append("gwas_columns")
                info = [
                    k,
                    x["projects"],
                    len(h),
                    ",".join(flags),
                    int("beta" in h0),
                    int("odds_ratio" in h0),
                    int("standard_error" in h0),
                    int("effect_allele_frequency" in h0),
                    "|".join(h)[:1500],
                ]
            else:
                info = None
        if note:
            d["state"] = "review"
            d["notes"] = ";".join(note)
        return d, info
    except Exception as e:
        d.update(state="error", notes=";".join(note + [str(type(e).__name__) + " " + str(e)[:220]]))
        return d, None


def main():
    rows = read("manifest.tsv")
    random.Random(43).shuffle(rows)
    start = time.time()
    counter = collections.Counter()
    with (
        (td / "probes.tsv").open("w") as f,
        (td / "gwas_headers.tsv").open("w") as g,
        ThreadPoolExecutor(int(os.environ.get("HI_THREADS", "16"))) as pool,
    ):
        wf = out(f, cols)
        wg = csv.writer(g, delimiter="\t", lineterminator="\n")
        wg.writerow(
            "file_id project columns missing_standard has_beta has_or has_se has_eaf fields".split()
        )
        for i, (r, info) in enumerate(pool.map(inspect, rows), 1):
            wf.writerow(r)
            counter[r["state"]] += 1
            if info:
                wg.writerow(info)
            if not i % 1500:
                print(i, round(time.time() - start, 1), counter, flush=True)
                f.flush()
    print(len(rows), counter, datetime.datetime.now(datetime.timezone.utc))


if __name__ == "__main__":
    main()
