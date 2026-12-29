from base import *
import subprocess, concurrent.futures, re, tempfile
from collections import Counter

G = Path("genetics")
keep = set(candidates())
data = list(rows(T / "manifest.tsv"))
g = next(x for x in data if x["modality"] == "基因注释")
an = [
    r
    for r in rows(g["path"])
    if r["Symbol"] in keep and re.fullmatch(r"NC_0000\d\d\.\d+", r["ChrAcc"])
]
assert len(set(x["Symbol"] for x in an)) == len(an)
print("not mapped", keep - set(x["Symbol"] for x in an), flush=True)
with open(G / "windows.txt", "w") as h:
    for x in an:
        c = int(x["ChrAcc"][3:9])
        a, b = sorted([int(x["ChrStart"]), int(x["ChrStop"])])
        print(c, max(1, a - 25000), b + 25000, x["Symbol"], file=h)
write(G / "coordinates.tsv", an)
studies = {x["project"]: x for x in rows(T / "studies.tsv")}
work = [x for x in data if x["source"] == "GWAS Catalog"]
assert len(work) == 956


def key(r):
    s = studies[r["projects"]]
    d = s["disease_ids"]
    return d


work.sort(key=lambda x: int(x["expected_bytes"]))
by = collections.defaultdict(list)
for r in work:
    by[key(r)].append(r)
work = sorted(work, key=lambda x: (by[key(x)].index(x), int(x["expected_bytes"])))


def scan(r):
    dest = G / "scans" / (studies[r["projects"]]["accession"] + ".txt")
    if dest.is_file():
        return
    assert os.stat(r["path"]).st_size == int(r["expected_bytes"])
    a = subprocess.run([exe, G / "windows.txt", r["path"]], stdout=subprocess.PIPE)
    if a.returncode:
        print("ERR", r["projects"], a.returncode, flush=True)
        return
    dest.with_suffix(".part").write_bytes(a.stdout)
    dest.with_suffix(".part").replace(dest)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "loci"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "scripts/loci.cpp", "-lz", "-o", exe], check=True
        )
        with concurrent.futures.ThreadPoolExecutor(int(os.getenv("GWAS_THREADS", "12"))) as pool:
            for i, _ in enumerate(pool.map(scan, work)):
                if i % 25 == 0:
                    print(i + 1, flush=True)
