from cells import *

u = {f.parent.name: json.load(open(f.parent / "meta.json")) for f in units.glob("*/READY")}
print(
    len(u),
    len(set(y["project"] for y in u.values())),
    sum(y["n"] for y in u.values()),
    Counter(y["scale"] for y in u.values()),
)
for p in sorted(proj):
    m = [x for x in u.values() if x["project"] == p]
    print(
        ("+" if m else "-"),
        p[:13],
        len(m),
        sum(r["n"] for r in m),
        (",".join(sorted(set(y["mode"] for y in m)))),
        (proj[p]["title"] or "")[:47],
    )
