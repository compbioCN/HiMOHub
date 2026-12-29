from info import *
import gzip, shutil, zipfile

k = sys.argv[1]
p = cache / (k + ".rds")
if k == "skin":
    src = gzip.open(cp(next(r["file_id"] for r in data("5bd01deb") if "Object" in r["name"])), "rb")
elif k == "nmo":
    z = zipfile.ZipFile(cp(data("E-GEAD-887")[0]["file_id"]))
    src = z.open("nmo25_pbmc.rds")
    assert z.getinfo("nmo25_pbmc.rds").file_size < 5e9
else:
    raise ValueError(k)
with src, p.open("wb") as dst:
    shutil.copyfileobj(src, dst, 2**20)
