import csv, gzip, subprocess, hashlib, tarfile, os
from pathlib import Path


def dg(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def crc(path):
    p = subprocess.run(["gzip", "-t", "--", str(path)], capture_output=True, text=True)
    return "PASS" if p.returncode == 0 else p.stderr.strip().split(": ")[-1]


rows = list(csv.DictReader(open("checks.tsv"), delimiter="\t"))
for a in rows:
    name = a["name"]
    assert name in ("UA_Endo12865963_FX1087.tar.gz", "UA_Endo12449300_FX9027.tar.gz")
    dst = Path("fresh_" + name + ".part")
    if not dst.exists():
        dst = Path("range_" + name + ".part")
    if not dst.exists() or dst.stat().st_size != int(a["expected_bytes"]):
        continue
    a.update(received_bytes=dst.stat().st_size, new_sha256=dg(dst), gzip_test=crc(dst))
    if a["gzip_test"] != "PASS":
        a["action"] = "discard_bad_crc"
        dst.unlink()
        continue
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
    dst.unlink()
    print(name, a["new_sha256"], a["action"])
with open("checks.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
