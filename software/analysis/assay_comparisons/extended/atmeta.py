from common import *

arr = []
for p in ("118253", "148403", "183257", "255396", "273008", "302115"):
    gs = {x["sample_id"]: x for x in gsm(p)}
    for r in files(p):
        if r["source_format"] != "bigwig":
            continue
        m = gs[r["name"].split("_")[0]]
        arr.append(
            dict(
                project=acc(p),
                file_id=r["file_id"],
                path=pt(r),
                name=r["name"],
                sid=m["sample_id"],
                title=m["title"],
                desc=m["characteristics_json"],
            )
        )
save("tracks.tsv", arr)
