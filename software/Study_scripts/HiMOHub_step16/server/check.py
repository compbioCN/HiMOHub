import sys, collections, os

sys.path.insert(0, "portal")
import version16 as m

v = m.v
c = v.clinical()
print(
    len(c),
    len(m.index),
    len([k for k in c if k not in m.index]),
    collections.Counter(t["kind"] for a in c.values() for t in a),
)
seen = set()
for k, a in c.items():
    for r in a:
        if (
            r["kind"]
            in ["Variant summary", "Indexed intervals", "Genomic intervals", "Signal track"]
            and r["kind"] not in seen
        ):
            seen.add(r["kind"])
            print(k, r["kind"], m.track(k, r)["rows"][0])
for k in m.index:
    try:
        z = m.feat(k, {})
    except Exception as e:
        print(k, e)
    else:
        if not z["rows"]:
            print("empty", k)
print("checked")
