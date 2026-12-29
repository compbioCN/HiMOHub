from base import *
import tarfile

g = Path("genetics")
with tarfile.open(g / "author_tables.tar", "w") as z:
    for a in rows(g / "source_index.tsv"):
        name = a["archive"] + a["number"] + ".gz"
        p = Path(os.environ["SC_CACHE"]) / "qtl" / name
        assert hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest() == a["sha256"]
        f = z.gettarinfo(str(p), arcname=name)
        f.uid = f.gid = 0
        f.mtime = 0
        f.uname = f.gname = ""
        with p.open("rb") as q:
            z.addfile(f, q)
print("PASS")
