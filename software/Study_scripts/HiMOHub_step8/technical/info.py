from staging import *

pk = key(h7 / "inventory/projects.tsv", "project")
fs = key(h7 / "inventory/files.tsv.gz")
gs = {(v["project"], v["sample_id"]): v for v in read(h7 / "inventory/geo_samples.tsv.gz")}


def primary(v):
    return v["project"].split("|")[0]


if __name__ == "__main__":
    print(Counter((pk[primary(v)]["species"], fs[f]["reference_hint"]) for f, v in rows.items()))
    print(
        Counter(gs.get((primary(v), fs[f]["gsm"]), {}).get("group_label") for f, v in rows.items())
    )
    print(
        Counter(gs.get((primary(v), fs[f]["gsm"]), {}).get("donor_field") for f, v in rows.items())
    )
    print(Counter(v["project"] for f, v in rows.items() if "|" in v["project"]))
    print(
        Counter(
            (v["project"], v["origin"])
            for f, v in rows.items()
            if v["origin"] == "raw_name" or int(v["input_barcodes"]) > 50000
        )
    )
    with open("projtxt", "w") as h:
        for id, x in enumerate(read("input.tsv")):
            print(id, x["project"], pk[primary(x)]["title"][:140], file=h)
