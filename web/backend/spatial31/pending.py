import csv, re, json, collections
from pathlib import Path

d = list(csv.DictReader(open("../../source_registry/tables/manifest.tsv"), delimiter="\t"))
reg = list(csv.DictReader(open("../spatial30/spatial_registry.tsv"), delimiter="\t"))
groups = {
    r["project"]: [x for x in d if r["project"] in x["projects"]]
    for r in reg
    if r["status"] == "Registry only"
}
if __name__ == "__main__":
    for k, g in groups.items():
        names = [x["name"] for x in g if "series_matrix" not in x["name"]]
        print(k, len(names), " ".join(dict.fromkeys(re.sub(r"\d+", "n", s) for s in names))[:174])
