from index16 import *

if __name__ == "__main__":
    groups = json.loads((dst / "index.json").read_text())
    e = {}
    sets = {}
    n = 0
    for p in (base / "probes").glob("*.json"):
        r = json.loads(p.read_text())
        k = r["key"]
        r.setdefault("columns", 1)
        r.setdefault("observed", r["features"])
        e.setdefault(str(r["idx"]), []).append(r)
    print("overlap", sum(k in items.key.values for a in e.values() for k in [v["key"] for v in a]))
    with Pool(6) as pool:
        for k, h, c in pool.imap_unordered(unpack, [v["key"] for a in e.values() for v in a]):
            sets.setdefault(h, []).append(k)
            n += c
            d = groups.setdefault(k.split("_")[0], {})
            for l in list(d):
                if k in d[l]:
                    d[l].remove(k)
            d.setdefault(h, []).append(k)
        pool.map(
            sorter, [(h, t) for h, t in sets.items() if not (dst / (h + ".keys.npy")).exists()]
        )
    print("extras", len(groups), len(e), n)
    (dst / "all.json").write_text(json.dumps(groups))
    (base / "extras.json").write_text(json.dumps(e))
