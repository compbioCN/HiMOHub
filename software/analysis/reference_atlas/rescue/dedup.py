from common import *

baseq = base / "units"
for d in baseq.iterdir():
    if not (d / "READY").exists():
        continue
    m = json.load(open(d / "meta.json"))
    if (
        (
            "GSE150672_Skin_Normalized" in m["source_name"]
            or re.search(r"GSE208161_Pt[0-9]+_Pt[0-9]+", m["source_name"])
        )
        or (m["project"] == "GEO/GSE196169" and m["scale"] != "counts")
        or "AGGREGATEMAPPED" in m["source_name"]
    ):
        (d / "READY").rename(d / "DUPLICATE")
        print(d.name)
