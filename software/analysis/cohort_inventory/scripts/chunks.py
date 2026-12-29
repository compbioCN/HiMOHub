from common import *
from concurrent.futures import ThreadPoolExecutor
import tempfile, shutil, time

cache = Path(os.environ.get("H7_TMP", here / ".h7-staging"))
files = {a["file_id"]: a for a in read(I / "tables/manifest.tsv")}
targets = {}
for key, j, d in folders():
    if key not in ["v1", "v2"]:
        continue
    z = next(read(d / "summary.tsv"))
    f = files[z["file_id"]]
    if not f["name"].endswith(".h5ad"):
        continue
    targets[j] = (key, j, d, z, f)


def copy_item(task):
    key, j, d, z, f = task
    dst = cache / f["file_id"]
    if dst.exists():
        return
    try:
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
            with open(f["path"], "rb") as orig:
                shutil.copyfileobj(orig, tmp, 8 << 20)
        assert os.stat(tmp.name).st_size == int(f["expected_bytes"])
        os.replace(tmp.name, dst)
        print("READY", j, dst.stat().st_size, flush=True)
    except Exception as err:
        print(j, err, flush=True)


if __name__ == "__main__":
    cache.mkdir(exist_ok=True)
    todo = {x[3]["file_id"]: x for x in targets.values()}
    with ThreadPoolExecutor(7) as pool:
        list(pool.map(copy_item, sorted(todo.values(), key=lambda x: int(x[4]["expected_bytes"]))))
