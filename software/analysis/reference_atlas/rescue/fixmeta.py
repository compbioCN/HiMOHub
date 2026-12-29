from cells import *

for f in units.glob("*/READY"):
    d = f.parent
    m = json.load(open(d / "meta.json"))
    p = m["project"]
    k = m["file_id"]
    if p != "GEO/GSE180759":
        continue
    anno = next(i for i in profiles[p] if "annotation" in files[i]["name"])
    with gzip.open(loc(anno), "rt") as a:
        anno = {hsh(p + "|" + r["nucleus_barcode"]): r for r in csv.DictReader(a, delimiter="\t")}
    obs = list(rows(d / "obs.tsv.gz"))
    for x in obs:
        v = anno[x["barcode"]]
        donor = hsh(p + "/donor/" + v["NBB_case"])
        arm = "control" if v["pathology"] == "control_white_matter" else "case"
        x.update(
            donor=donor,
            arm=arm,
            label=v["cell_type"],
            site=v["pathology"],
            mode="nucleus",
            tissue="brain",
        )
    save(d / "obs2.tsv.gz", obs)
    os.replace(d / "obs2.tsv.gz", d / "obs.tsv.gz")
    m.update(metadata_v=3, tissue="brain", mode="nucleus")
    (d / "meta2.json").write_text(json.dumps(m))
    os.replace(d / "meta2.json", d / "meta.json")
    print(p, len(obs), Counter(x["arm"] for x in obs), len(set(x["donor"] for x in obs)))
    with open("changed.txt", "a") as h:
        print(d.name, file=h)
