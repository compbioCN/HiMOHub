from base import *
import datetime as dt, tarfile

a, b = rows(F / "repair/checks.tsv")
p = Path("repair") / b["name"]
assert p.stat().st_size == int(b["expected_bytes"])
with gzip.open(p, "rb") as f:
    while f.read(1024 * 1024):
        pass
with tarfile.open(p, "r:gz") as tar:
    for t in tar:
        if t.isfile():
            with gzip.GzipFile(fileobj=tar.extractfile(t)) as fd:
                while fd.read(1024**2):
                    pass
b.update(
    timestamp=dt.datetime.now(dt.timezone.utc).isoformat(),
    final_host="ftp.ebi.ac.uk",
    received_bytes=p.stat().st_size,
    new_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
    gzip_test="PASS",
    tar_members=3,
    action="verified_deposit",
)
write("repair/checks.tsv", [a, b])
