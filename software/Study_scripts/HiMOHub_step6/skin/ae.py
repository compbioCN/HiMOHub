from common import *
import shutil

s = {x["file_id"]: x for x in read(s5 / "atlas/staged.tsv")}
out = []
for x in read(p2 / "design/analyses.tsv"):
    if x["job"] not in ae:
        continue
    b = s[x["file_id"]]
    dst = dk / (x["job"] + ".txt")
    if not dst.exists():
        shutil.copyfile(b["source"], dst)
    assert sha(dst) == b["sha256"]
    out.append(dict(job=x["job"], file_id=x["file_id"], name=b["name"], sha256=b["sha256"]))
save("ae.tsv", out)
