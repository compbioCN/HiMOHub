from common import *
from concurrent.futures import ThreadPoolExecutor
import h5py, zipfile, tarfile


def audit(v):
    p = v["project"]
    name = v["name"]
    fid = v["file_id"]
    src = toid(v)
    s = int(src.exists())
    if not s:
        src = Path(v["original_path"])
    try:
        n = src.stat().st_size
        with src.open("rb") as f:
            magic = f.read(12).hex()
        status = "ok" if n == int(v["expected_bytes"]) else "mismatch"
        return [p, name, fid, v["disposition"], v["expected_bytes"], n, magic, s, status]
    except Exception as exc:
        return [p, name, fid, v["disposition"], v["expected_bytes"], "", "", s, type(exc).__name__]


with ThreadPoolExecutor(3) as t:
    qa = list(t.map(audit, (v for p in files for v in files[p])))
write(
    "file_audit.tsv.gz",
    "project name file_id initial_class expected observed magic12 staged check",
    qa,
)
print(collections.Counter(r[-1] for r in qa), flush=True)
d = []
members = []
for p in sorted(files):
    for v in files[p]:
        n = v["name"]
        src = toid(v)
        if not src.exists():
            continue
        if n.endswith(("dcc.gz", ".dcc")):
            s = content(v).read()
            hits = re.findall(rb"^(RTS\d+),(\d+)\r?$", s, re.M)
            d.append(
                [
                    p,
                    v["file_id"],
                    n.split("_")[0],
                    len(hits),
                    len({r[0] for r in hits}),
                    sum(int(r[1]) for r in hits),
                    sum(int(r[1]) > 0 for r in hits),
                ]
            )
        if n.endswith(".zip"):
            with zipfile.ZipFile(src) as f:
                members.extend([p, v["file_id"], a.filename, a.file_size] for a in f.infolist())
        if n.endswith(".tar.gz"):
            with tarfile.open(src, "r|gz") as f:
                members.extend([p, v["file_id"], a.name, a.size] for a in f)
write("archive_index.tsv.gz", "project file_id member size", members)
write("dcc_qc.tsv", "project file_id gsm RTS_rows RTS_unique counts detected", d)
an = []
for v in sourceids(bio, "geojson"):
    for z in json.load(content(v))["features"]:
        a = z["properties"]
        q = np.array(z["geometry"]["coordinates"][0])
        assert z["geometry"]["type"] == "Polygon" and np.array_equal(q[0], q[-1])
        x, y = q.T
        area = 0.5 * abs(np.dot(x[:-1], y[1:]) - np.dot(y[:-1], x[1:]))
        an.append(
            [bio, v["file_id"], a["roi_id"], a["name"], x.min(), y.min(), x.max(), y.max(), area]
        )
write("akoya_roi.tsv", "project file_id roi name xmin ymin xmax ymax native_area", an)
print(len(d), len(members), len(an))
