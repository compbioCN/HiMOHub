from publish import *

v = {}
for file in (here / "evidence").glob("*.gz"):
    p, o = json.load(gzip.open(file))
    for i, g in enumerate(o.get("Sample_geo_accession", [[]])[0]):
        c = {
            k.split(": ", 1)[0]: k.split(": ", 1)[1]
            for z in o.get("Sample_characteristics_ch1", [])
            if i < len(z) and ": " in (k := z[i])
        }
        v[g] = (o["Sample_title"][0][i], c)
if __name__ == "__main__":
    for j, x in enumerate(read("input.tsv")):
        fs0 = [f for f in rows if rows[f]["project"] == x["project"] and f not in ex]
        if not fs0:
            continue
        labels = [v.get(gsm(f), ("?", {})) for f in fs0]
        a, b = labels[0]
        ct = set(a for _, q in labels for a in q)
        try:
            meta = annotate(fs0[0])
        except:
            meta = {}
        print(
            j,
            len(labels),
            primary(x)[-6:],
            bool(meta.get("donor")),
            meta.get("mode"),
            "/".join(t for t, q in labels[:2])[:64] if a != "?" else rows[fs0[0]]["name"][:35],
            ",".join(sorted(ct))[:83],
            sep="\t",
        )
