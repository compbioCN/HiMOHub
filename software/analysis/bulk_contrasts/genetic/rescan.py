from stage_gwas import *
import subprocess

outdir = work / "scans"
outdir.mkdir(exist_ok=True)
genes = gp | {x["Symbol"] for x in read(old / "genetics/coordinates.tsv")}
with gzip.open(work / "annotation", "rt") as f:
    coords = [
        r
        for r in csv.DictReader(f, delimiter="\t")
        if r["Symbol"] in genes and re.fullmatch(r"NC_0000\d\d\.\d+", r["ChrAcc"])
    ]
assert len(set(z["Symbol"] for z in coords)) == len(coords)
print(
    "coords", len(coords), "missing", sorted(genes - set(z["Symbol"] for z in coords)), flush=True
)
with open(work / "windows", "w") as f:
    for r in coords:
        c = int(r["ChrAcc"][3:9])
        lo, hi = sorted([int(r["ChrStart"]), int(r["ChrStop"])])
        print(c, max(1, lo - 25000), hi + 25000, r["Symbol"], file=f)
write(
    "coordinates.tsv",
    "gene ensembl chr start stop flank panel104 renal12",
    (
        [
            z["Symbol"],
            z["EnsemblGeneID"],
            int(z["ChrAcc"][3:9]),
            *sorted([int(z["ChrStart"]), int(z["ChrStop"])]),
            25000,
            int(z["Symbol"] in g1),
            int(z["Symbol"] in g2),
        ]
        for z in coords
    ),
)
subprocess.run(["g++", "-std=c++17", "-O3", "scan.cpp", "-lz", "-o", work / "scan"], check=True)
local = {k for k, v in build()}
todo = [z for z in studies if z["project"] in local]
support = defaultdict(list)
for r in studies:
    if trait(r) and r["project"] not in local:
        support[r["disease_id"]].append(r)
for x in support.values():
    x.sort(key=lambda z: int(manifest[z["file_id"]]["expected_bytes"]))
for i in range(max(len(v) for v in support.values())):
    todo.extend(x[i] for x in support.values() if len(x) > i)
write(
    "rescan_targets.tsv",
    "project trait disease_id file_id url",
    (
        [r["project"], r["trait"], r["disease_id"], r["file_id"], manifest[r["file_id"]]["url"]]
        for r in todo
    ),
)


def scan(row):
    k = row["project"]
    r = manifest[row["file_id"]]
    p = work / k if k in local else Path(r["path"])
    dst = outdir / k
    if not dst.exists():
        assert int(r["expected_bytes"]) == p.stat().st_size
        z = subprocess.run([work / "scan", work / "windows", p], capture_output=True, check=True)
        h = z.stdout.splitlines()[0].decode().split("\t")
        assert h == [row["rows"], row["coordinates"]]
        dst.write_bytes(z.stdout)
    return k


with ThreadPoolExecutor(int(os.getenv("G5THREADS", "6"))) as tp:
    for n, k in enumerate(tp.map(scan, todo)):
        print(n + 1, k, flush=True)
