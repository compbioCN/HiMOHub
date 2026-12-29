from shared import *
import subprocess

q = tmp / "replay" / "task"
q.mkdir(exist_ok=True, parents=True)
for x in [P2, path("3"), path("3b"), F, path("1")]:
    if not (q.parent.parent / x.name).exists():
        (q.parent.parent / x.name).symlink_to(x)
if not (q / "sources").exists():
    (q / "sources").symlink_to(S / "bulk/sources")
(q / "work").mkdir(exist_ok=True)
subprocess.run([sys.executable, str(S / "bulk/scripts/new.py")], cwd=q, check=True)
found = defaultdict(dict)
for _, r in cons():
    if "_derived" not in r["filename"]:
        continue
    p = q / "work" / (r["project"].split("GSE")[-1] + ".gz")
    assert hashs(p) == r["sha256"]
    found[r["file_id"]] = dict(
        file_id=r["file_id"],
        name=r["filename"],
        source="replay scripts/derived.py",
        sha256=hashs(p),
        size=p.stat().st_size,
        expected=r["sha256"],
    )
save("atlas/rebuilt.tsv", found.values())
