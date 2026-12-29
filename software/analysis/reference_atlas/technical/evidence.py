from info import *
import re

target = {primary(x) for x in rows.values()}


def scan(x):
    p = x["projects"]
    f = x["file_id"]
    path = Path(x["path"])
    out = {}
    try:
        with gzip.open(path, "rt", errors="replace") as h:
            for line in h:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if not line.startswith(
                    (
                        "!Series_summary",
                        "!Series_overall_design",
                        "!Sample_geo_accession",
                        "!Sample_extract_protocol_ch1",
                        "!Sample_source_name_ch1",
                        "!Sample_title",
                        "!Sample_characteristics_ch1",
                        "!Sample_library_strategy",
                    )
                ):
                    continue
                k, *v = next(csv.reader([line.strip()], delimiter="\t"))
                out.setdefault(k[1:], []).append(v)
        with gzip.open(here / "evidence" / (f + ".json.gz"), "wt", compresslevel=1) as h:
            json.dump([p, out], h)
    except Exception as e:
        print(p, e)


if __name__ == "__main__":
    (here / "evidence").mkdir(exist_ok=True)
    files = [
        x
        for x in mf.values()
        if "_series_matrix" in x["name"]
        and x["name"].endswith(".gz")
        and any(p in target for p in x["projects"].split("|"))
    ]
    print(len(files))
    for x in files:
        scan(x)
