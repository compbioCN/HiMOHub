from lib import *

for code in sys.argv[1:]:
    q = index["GSE" + code]
    a = q[0]
    c = Counter()
    for z in q:
        for kv in json.loads(z["characteristics_json"]):
            c[kv.split(": ")[0]] += 1
    print(
        code,
        a["title"][:65],
        a["source_name"][:40],
        a["characteristics_json"][:380],
        len(set(x["donor_id"] for x in q)),
    )
