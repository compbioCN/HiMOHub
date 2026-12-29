from lib import *
from concurrent.futures import ThreadPoolExecutor


def stage(k):
    v = manifest[k]
    p = cache / v["name"]
    if not p.exists():
        with open(v["path"], "rb") as f, p.with_suffix(".tmp").open("wb") as out:
            while z := f.read(1024 * 1024):
                out.write(z)
        assert p.with_suffix(".tmp").stat().st_size == int(v["expected_bytes"])
        p.with_suffix(".tmp").replace(p)
    with p.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    a = samples[k]
    d = a[0]
    with gzip.open(p, "rt", errors="replace") as f:
        info = []
        for t in f:
            if t.startswith("!Sample_data_processing") or t.startswith("!Series_overall_design"):
                info.append(t.strip().split("\t")[1][:310])
            if t.startswith("!series_matrix_table_begin"):
                break
        first = f.readline().split("\t")
        line = f.readline().split("\t")
        assert len(first) == len(a) + 1
        with (cache / (v["name"] + ".meta")).open("w") as m:
            print("\n".join(info), line[:6], file=m)
    return [k, d["project"], v["name"], len(a), sha]


if __name__ == "__main__":
    keys = sorted(samples, key=lambda k: int(manifest[k]["expected_bytes"]), reverse=True)
    with ThreadPoolExecutor(3) as t:
        out = []
        for r in t.map(stage, keys):
            print(r[1], flush=True)
            out.append(r)
    write("staged.tsv", "file_id project name samples sha256", out)
