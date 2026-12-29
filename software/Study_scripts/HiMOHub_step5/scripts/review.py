from shared import *

info = {x["idx"]: x for x in rd(tmp / "review.tsv")}
fix = {}
for cat, keys, note in [
    ("PBMC", "58 59 318 370 454 472", "mononuclear fraction recorded by GEO"),
    ("unpooled", "260", "discordant whole blood and PBMC annotations"),
    ("unpooled", "344 355 415 460 475 489", "isolated cells or enriched populations"),
    ("unpooled", "435 436 538", "culture or stromal cell series"),
    ("unpooled", "20 21 29", "fiber microdissection or epidermis only"),
    ("unpooled", "368", "urine, earlier blood label conflicts"),
    ("unpooled", "505 525 526", "sample missing from frozen GEO index"),
]:
    for k in keys.split():
        fix[k] = (cat, note)
a = list(rd("atlas/design.tsv"))
review = []
for r in a:
    k = r["idx"]
    if k not in info:
        continue
    x = info[k]
    now, note = fix.get(k, (r["compartment"], "as coded, mixed tissue labels allowed"))
    assert x["project"] == r["project"]
    review.append(
        dict(
            idx=k,
            project=x["project"],
            initial=r["compartment"],
            reviewed=now,
            reason=note,
            cell_label=x["cell"],
            tissue_label=x["tissue"],
        )
    )
    r["compartment"] = now
save("atlas/label_audit.tsv", review)
save("atlas/design.tsv", a)
