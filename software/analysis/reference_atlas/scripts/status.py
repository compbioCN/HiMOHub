from source import *

s = Counter()
r = Counter()
U = {
    tag(str(d.parent)): d.parent
    for w in ["incoming", "rescue", "technical"]
    for d in sorted(Path(w, "units").glob("*/READY"))
}
for k, d in U.items():
    p = Path("core/units", k, "qc.json")
    if not p.exists():
        continue
    v = json.loads(p.read_text())
    src = d.parts[0]
    for a in ["n", "nqc", "labels", "sample", "donors"]:
        s[src, a] += v[a]
    r["project", v["project"]] += v["nqc"]
print(time.ctime(), len(U), len(r))
print(s)
print(len(list(Path("core/units").glob("*/error"))))
