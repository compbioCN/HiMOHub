from plan import *

with open(os.getenv("PREVIOUS_GEO", "../../shared_controls/geo/geo_projects.tsv")) as f:
    pr = {v["project"][7:]: v for v in csv.DictReader(f, delimiter="\t")}
known = set(q["gse"] for q in csv.DictReader(open("contrasts.tsv"), delimiter="\t")) | {
    "179590",
    "296117",
    "267033",
}
