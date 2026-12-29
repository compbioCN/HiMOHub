from peek import *
from concurrent.futures import ThreadPoolExecutor
import os, shutil, hashlib

work = Path(os.getenv("WORK", "work"))
work.mkdir(exist_ok=True)
files = {v["file_id"]: v for v in tsv(p1 / "tables/manifest.tsv")}


def cp(k):
    r = data[k]
    z = row(k)
    fid = z["file_id"]
    src = files[fid]
    f = Path(src["path"])
    target = work / z["filename"]
    if not target.exists():
        shutil.copyfile(f, target)
    h = hashlib.sha256(target.read_bytes()).hexdigest()
    assert h == z["sha256"]
    print(k, r["project"], target.stat().st_size, flush=True)
    return dict(project=r["project"], file_id=fid, sha256=h, filename=z["filename"], source=str(f))


seen = set()
ks = []
for k in bulk + ref:
    r = data[k]
    if r.get("category") == "bulk2" or r["project"] in seen:
        continue
    seen.add(r["project"])
    ks.append(k)
with ThreadPoolExecutor(3) as e:
    out("staged.tsv", list(e.map(cp, ks)))
