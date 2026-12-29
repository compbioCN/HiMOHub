"""Compare just two E-MTAB-14039 GEO-independent processed archives with official EBI BioStudies copies."""

import csv, os, io, hashlib, subprocess, time, urllib.request, concurrent.futures, tempfile, sys, gzip, tarfile
from pathlib import Path
from urllib.parse import urlparse
from datetime import datetime, timezone

os.chdir(Path(__file__).parent)


def read(fp):
    with open(fp) as f:
        return list(csv.DictReader(f, delimiter="\t"))


F = read("../extra/archive_failures.tsv")
M = {a["file_id"]: a for a in read("../../source_registry/tables/manifest.tsv")}
assert len(F) == 2 and {r["name"] for r in F} == {
    "UA_Endo12865963_FX1087.tar.gz",
    "UA_Endo12449300_FX9027.tar.gz",
}


def dg(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def crc(path):
    p = subprocess.run(["gzip", "-t", "--", str(path)], capture_output=True, text=True)
    return "PASS" if p.returncode == 0 else p.stderr.strip().split(": ")[-1]


def check(row):
    f = M[row["file_id"]]
    name = f["name"]
    assert (
        name == row["name"]
        and f["url"] == "https://www.ebi.ac.uk/biostudies/files/E-MTAB-14039/" + name
    )
    path = Path(f["path"])
    a = dict(
        timestamp=datetime.now(timezone.utc).isoformat(),
        name=name,
        file_id=row["file_id"],
        expected_bytes=f["expected_bytes"],
        original_gzip=crc(path),
        original_sha256=dg(path),
        staged_matches="",
        source_url=f["url"],
        final_host="",
        received_bytes="",
        new_sha256="",
        gzip_test="",
        tar_members="",
        action="",
    )
    a["staged_matches"] = int(a["original_sha256"] == row["sha256"])
    print(name, a["original_gzip"], flush=True)
    if a["original_gzip"] == "PASS":
        a["action"] = "original_ok"
        return a
    if Path(name).exists():
        (prev,) = [v for v in read("checks.tsv") if v["name"] == name]
        assert (
            prev["action"] == "verified_deposit"
            and dg(name) == prev["new_sha256"]
            and crc(name) == "PASS"
        )
        return prev
    try:
        with tempfile.NamedTemporaryFile(prefix="fetch_", dir=".") as temp:
            dst = Path(temp.name)
            with urllib.request.urlopen(
                urllib.request.Request(
                    f["url"],
                    headers={
                        "Accept-Encoding": "identity",
                        "User-Agent": "HiMOHub file integrity check/1",
                    },
                ),
                timeout=75,
            ) as res:
                a["final_host"] = urlparse(res.url).hostname
                assert res.status == 200
                while True:
                    b = res.read(1024 * 1024)
                    if not b:
                        break
                    temp.write(b)
                    if temp.tell() > int(f["expected_bytes"]) + 1024 * 1024:
                        raise ValueError("unexpected size")
                    if temp.tell() % (20 * 1024**2) == 0:
                        print(name, temp.tell(), flush=True)
            temp.flush()
            a.update(received_bytes=dst.stat().st_size, new_sha256=dg(dst), gzip_test=crc(dst))
            if a["gzip_test"] != "PASS":
                a["action"] = "discard_bad_crc"
                return a
            if a["received_bytes"] != int(f["expected_bytes"]):
                a["action"] = "discard_wrong_size"
                return a
            with tarfile.open(dst, "r:gz") as tf:
                files = [v for v in tf if v.isfile()]
                a["tar_members"] = len(files)
                for k in ("barcodes.tsv", "features.tsv", "matrix.mtx"):
                    assert any(k in v.name for v in files), k
                for v in files:
                    if v.name.endswith(".gz"):
                        with gzip.GzipFile(fileobj=tf.extractfile(v)) as check:
                            while check.read(1024 * 1024):
                                pass
            if Path(name).exists():
                assert dg(name) == a["new_sha256"]
            else:
                os.link(dst, name)
            a["action"] = "verified_deposit"
    except Exception as e:
        a["action"] = f"{type(e).__name__} {str(e)}"[:160]
    print(name, a, flush=True)
    return a


with concurrent.futures.ThreadPoolExecutor(2) as ex:
    logs = list(ex.map(check, F))
with open("checks.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(logs[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(logs)
