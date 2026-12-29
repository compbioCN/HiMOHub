from series import *

u = {f.parent.name: json.load(open(f.parent / "meta.json")) for f in units.glob("*/READY")}


def line(p):
    m = [x for x in u.values() if x["project"] == p]
    if not m:
        return
    if p.startswith("GEO"):
        t = list(readseries(p))

        def us(k):
            return list(dict.fromkeys(z.get(k, "")[:43] for z in t))[:4]

        print(
            p[7:],
            str(us("title"))[:83],
            str(us("source_name_ch1"))[:100],
            str(us("tissue"))[:44],
            str(us("disease"))[:63],
            flush=True,
        )
    else:
        print(p[:22], proj[p]["title"][:90], flush=True)


with cf.ThreadPoolExecutor(4) as pool:
    list(pool.map(line, sorted(proj)))
