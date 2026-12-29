from common import *
import sys

for gg in sys.argv[1:]:
    g = int(gg)
    print(g, bps.get("GEO/GSE" + gg, {}).get("title"))
    for i, x in enumerate(files(g)[:3]):
        print(x["name"], x["actual_bytes"])
        p = path_for(x["file_id"])
        if not x["name"].endswith(".gz"):
            continue
        with gzip.open(p, "rt", errors="replace") as f:
            if "series_matrix" in x["name"]:
                for l in f:
                    if l.startswith(
                        ("!Series_summary", "!Series_overall_design", "!Sample_data_processing")
                    ):
                        print(l.strip()[:450])
                    if l.startswith("!series_matrix_table_begin"):
                        break
            for _ in range(2):
                print(next(f, "")[:140].rstrip())
    S = samples(g)
    for r in S[:3]:
        print(r["title"], r["characteristics_json"][:380])
    for i in range(12):
        vals = Counter(
            json.loads(x["characteristics_json"])[i]
            for x in S
            if len(json.loads(x["characteristics_json"])) > i
        )
        if not vals:
            break
        if len(vals) < 15:
            print(dict(vals))
