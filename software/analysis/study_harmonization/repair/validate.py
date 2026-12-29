"""Read-only verification of two deposited 10x archives and their original objects."""

from pathlib import Path
import csv, tarfile, gzip, hashlib, json, os, subprocess
import numpy as np

os.chdir(Path(__file__).parent)


def rows(f):
    with open(f) as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


m = {r["file_id"]: r for r in rows("../../source_registry/tables/manifest.tsv")}
out = []

for item in rows("checks.tsv"):
    name = item["name"]
    assert name in ("UA_Endo12865963_FX1087.tar.gz", "UA_Endo12449300_FX9027.tar.gz")
    oldfile = Path(m[item["file_id"]]["path"])
    with open(oldfile, "rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == item["original_sha256"]
    old = {}
    with tarfile.open(oldfile, "r:gz") as oldtar:
        for v in oldtar:
            if not v.isfile():
                continue
            key = Path(v.name).name
            original = oldtar.extractfile(v).read()
            code = hashlib.sha256(original).hexdigest()
            try:
                with gzip.GzipFile(fileobj=__import__("io").BytesIO(original)) as src:
                    while src.read(2**20):
                        pass
                result = "PASS"
            except Exception as exc:
                result = f"{type(exc).__name__}: {str(exc)}"
            old[key] = (code, result)
    if item["action"] != "verified_deposit":
        assert not Path(name).exists()
        out.append(
            {
                "name": name,
                "entries": {key: {"old_sha256": v[0], "old_gzip": v[1]} for key, v in old.items()},
            }
        )
        continue
    assert Path(name).stat().st_size == int(item["expected_bytes"])
    with open(name, "rb") as f:
        assert (
            hashlib.file_digest(f, "sha256").hexdigest()
            == item["new_sha256"]
            != item["original_sha256"]
        )
    subprocess.run(["gzip", "-t", "--", name], check=True)
    with tarfile.open(name, "r:gz") as tar:
        tab = {Path(v.name).name: v for v in tar if v.isfile()}
        assert set(tab) == {"matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"}
        fields = {}
        for key, v in tab.items():
            with tar.extractfile(v) as f:
                sh = hashlib.file_digest(f, "sha256").hexdigest()
            fields[key] = {
                "old_sha256": old[key][0],
                "old_gzip": old[key][1],
                "new_sha256": sh,
                "new_gzip": "PASS",
                "same_file": sh == old[key][0],
            }
            with gzip.GzipFile(fileobj=tar.extractfile(v)) as src:
                if key == "matrix.mtx.gz":
                    fmt = src.readline().strip()
                    assert fmt.startswith(b"%%MatrixMarket matrix coordinate integer general"), fmt
                    line = src.readline()
                    while line.startswith(b"%"):
                        line = src.readline()
                    nr, nc, nnz = map(int, line.split())
                    k = total = 0
                    while True:
                        chunk = src.read(4 * 1024**2)
                        if not chunk:
                            break
                        if not chunk.endswith(b"\n"):
                            chunk += src.readline()
                        xyz = np.fromstring(chunk, dtype=np.int64, sep=" ").reshape(-1, 3)
                        assert len(xyz) == chunk.count(b"\n") + int(not chunk.endswith(b"\n"))
                        assert xyz.min() >= 1 and xyz[:, 0].max() <= nr and xyz[:, 1].max() <= nc
                        k += len(xyz)
                        total += int(xyz[:, 2].sum())
                    assert k == nnz
                    fields[key].update(rows=nr, columns=nc, nnz=nnz, umi=total)
                else:
                    labels = [l.split(b"\t")[0].strip() for l in src]
                    assert len(set(labels)) == len(labels) and all(labels)
                    fields[key]["n"] = len(labels)
        assert nr == fields["features.tsv.gz"]["n"] and nc == fields["barcodes.tsv.gz"]["n"]
        print(name, nr, nc, nnz, total, flush=True)
        out.append({"name": name, "entries": fields})
Path("validation.json").write_text(json.dumps(out, indent=2) + "\n")
