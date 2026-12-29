from remote import *
import gzip, tarfile

r = next(x for x in rows(T / "manifest.tsv") if x["name"] == "UA_Endo12865963_FX1087.tar.gz")
s = int(r["expected_bytes"])
p = scratch / "fx"
step = 1024**2
known = json.loads((F / "repair/partial_comparison.json").read_text())
a = Path(r["path"]).open("rb").read(known["official_prefix_bytes"])
assert hashlib.sha256(a).hexdigest() == known["sha256_prefix_local_and_EBI"]
for i in range(len(a) // step):
    f = p / str(i)
    v = a[i * step : (i + 1) * step]
    if f.exists():
        assert f.read_bytes() == v
    else:
        f.write_bytes(v)


def fill(i):
    f = p / str(i)
    if f.exists():
        return
    url = "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/039/E-MTAB-14039/Files/" + r["name"]
    start = i * step
    end = min(start + step, s)
    try:
        data = b"".join(
            part(url, j, min(end, j + 262144) - 1, s, 5) for j in range(start, end, 262144)
        )
        assert len(data) == end - start
        f.write_bytes(data)
        print("recovered", i, flush=True)
    except Exception as e:
        print("failed", i, repr(e), flush=True)


n = (s + step - 1) // step
with cf.ThreadPoolExecutor(3) as pool:
    list(pool.map(fill, range(n)))
target = scratch / "rebuilt.tmp"
with target.open("wb") as h:
    for i in range(n):
        h.write((p / str(i)).read_bytes())
assert target.stat().st_size == s
subprocess.run(["gzip", "-t", target], check=True)
with tarfile.open(target, "r:gz") as tf:
    for m in tf:
        if m.isfile() and m.name.endswith(".gz"):
            y = gzip.decompress(tf.extractfile(m).read())
            print(m.name, len(y))
dst = Path("repair") / r["name"]
shutil.copyfile(target, dst)
