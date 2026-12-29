"""Preserve all source bytes. Materialize only structurally verified, format-correct copies."""

from pathlib import Path
import gzip, subprocess, io, csv, hashlib, tarfile, bz2, zipfile, tempfile, os, collections, shutil
from concurrent.futures import ThreadPoolExecutor

root = Path(__file__).resolve().parents[1]
td = root / "tables"


def read(name):
    with (td / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


manifest = {x["file_id"]: x for x in read("manifest.tsv")}


def correct(r):
    x = manifest[r["file_id"]]
    p = Path(x["path"])
    name = p.name
    key = x["file_id"]
    folder = root / "normalized" / key[:2] / key
    target = folder / name
    action = issue = ""
    newpath = ""
    digest = ""
    status = "unresolved"
    try:
        with p.open("rb") as f:
            sig = f.read(8)
        if (
            r["notes"] == "binary_table"
            and sig[:2] == b"\x1f\x8b"
            and x["projects"] == "GEO/GSE292999"
        ):
            with gzip.open(p, "rt", encoding="utf-16") as g:
                data = g.read()
            assert data.startswith("Gene Symbol\t") and data.count("\n") > 100
            folder.mkdir(parents=True, exist_ok=True)
            b = gzip.compress(data.encode("utf-8"), mtime=0)
            digest = hashlib.sha256(b).hexdigest()
            target.write_bytes(b)
            status = "normalized"
            newpath = str(target.relative_to(root))
            action = "utf16_to_utf8_gzip"
        elif r["notes"] == "xlsx_extension" and sig[:2] == b"\x1f\x8b":
            with gzip.open(p, "rb") as src, tempfile.SpooledTemporaryFile(4 * 2**20) as s:
                shutil.copyfileobj(src, s)
                with zipfile.ZipFile(s) as z:
                    assert "xl/workbook.xml" in z.namelist() and not z.testzip()
            status = "verified"
            action = "gzip_wrapped_xlsx"
        elif (
            r["notes"].startswith("gz_extension")
            and x["projects"] in ("GEO/GSE283882", "GEO/GSE162577")
        ) or (r["notes"] == "tar_extension" and x["projects"] == "GEO/GSE179590"):
            folder.mkdir(parents=True, exist_ok=True)
            tmp = target.with_name(".building")
            with (
                tmp.open("wb") as fh,
                gzip.GzipFile(fileobj=fh, filename="", mtime=0, mode="wb", compresslevel=2) as dst,
            ):
                if sig.startswith(b"Rar!"):
                    names = subprocess.check_output(
                        ["bsdtar", "-tf", str(p)], timeout=90
                    ).splitlines()
                    assert len(names) == 1 and name.removesuffix(".gz").endswith(names[0].decode())
                    with subprocess.Popen(
                        ["bsdtar", "-xOf", str(p)], stdout=subprocess.PIPE
                    ) as proc:
                        shutil.copyfileobj(proc.stdout, dst, 2**20)
                        if proc.wait() != 0:
                            raise ValueError("rar decoding failed")
                    action = "rar_to_gzip"
                elif sig[:2] == b"\x1f\x8b":
                    with gzip.open(p, "rb") as g, bz2.open(g, "rb") as src:
                        shutil.copyfileobj(src, dst, 2**20)
                    action = "gzip_bzip2_tar_to_targz"
                else:
                    assert r["detected"] in ("mtx", "text")
                    with p.open("rb") as src:
                        shutil.copyfileobj(src, dst, 2**20)
                    action = "plain_to_gzip"
            with gzip.open(tmp, "rb") as f:
                first = f.read(512)
                if name.endswith(".mtx.gz"):
                    assert first.startswith(b"%%MatrixMarket")
                elif name.endswith(".tsv.gz"):
                    assert b"\0" not in first and first.strip()
                elif name.endswith(".tar.gz"):
                    tarfile.TarInfo.frombuf(first, "utf-8", "strict")
                while f.read(2**20):
                    pass
            with tmp.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            os.replace(tmp, target)
            status = "normalized"
            newpath = str(target.relative_to(root))
    except Exception as e:
        issue = type(e).__name__ + " " + str(e)[:160]
    return [key, x["projects"], name, r["notes"], status, action, newpath, digest, issue]


if __name__ == "__main__":
    probes = read("probes.tsv")
    assert len(probes) == len(manifest)
    with ThreadPoolExecutor(4) as pool:
        data = list(pool.map(correct, (x for x in probes if x["state"] in ("error", "review"))))
    with (td / "corrections.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("file_id project name finding outcome action relative_path sha256 notes".split())
        w.writerows(data)
    print(collections.Counter((x[1], x[4], x[5]) for x in data))
    print([x[1:6] + [x[-1]] for x in data if x[4] == "unresolved"][:10])
