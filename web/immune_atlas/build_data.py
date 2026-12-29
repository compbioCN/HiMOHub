"""Join by source accession, never by release-local row numbers."""

from inspect69 import D, s
from collections import defaultdict
import openpyxl, json, os, math, csv

book = openpyxl.load_workbook(
    os.environ["HIMOHUB_PROGRAM_WORKBOOK"], read_only=True, data_only=True
)


def rows(k):
    it = book[k].values
    keys = next(it)
    for record in it:
        yield dict(zip(keys, record))


def keep(r, keys):
    return {k: r[k] for k in keys.split()}


with (D.parent / "program_discovery/evaluation/bulk/contexts.tsv").open() as file:
    original = {r["idx"]: r for r in csv.DictReader(file, delimiter="\t")}
registry = defaultdict(list)
for r in s.public_cat["rows"]:
    registry[r["project"]].append(r)
studies = defaultdict(list)
contexts = {}
unique = set()
names = {}
for r in rows("B | Bulk contrasts"):
    family = r["family"]
    (entry,) = registry[r["project"]]
    assert entry["assay"] == ("Microarray" if r["assay"] == "array" else "Bulk RNA")
    key = (r["dx"], r["site"], family)
    assert 0 <= r["q"] <= 1 and 0 <= r["p"] <= 1
    assert r["lo"] <= r["effect"] <= r["hi"]
    studies[key].append(
        dict(
            **keep(r, "project block features size case ref effect lo hi p q"),
            id=entry["idx"],
            contrast=str(r["idx"]),
            assay=entry["assay"],
        )
    )
    source = original[str(r["idx"])]
    assert (
        source["project"],
        source["disease_id"],
        source["compartment"],
        source["block"],
        int(source["n1"]),
        int(source["n0"]),
    ) == (r["project"], r["dx"], r["site"], r["block"], r["case"], r["ref"])
    studies[key][-1].update(
        keep(source, "group1 group0 covariates unit role"), comparison=source["contrast"]
    )
    unique.add(r["project"])
    assert names.setdefault(family, r["family_name"]) == r["family_name"]
for r in rows("B | Bulk contexts"):
    key = (r["dx"], r["site"], r["family"])
    assert key not in contexts and key in studies
    assert names[r["family"]] == r["name"]
    assert r["blocks"] == len({t["block"] for t in studies[key]}) >= 2
    assert 0 <= r["q"] <= 1
    selected = {}
    for t in sorted(studies[key], key=lambda t: (-t["size"], t["contrast"])):
        selected.setdefault(t["block"], t)
    kept = list(selected.values())
    for x in ["case", "ref"]:
        assert sum(t[x] for t in kept) == r[x], (key, x, r[x], sum(t[x] for t in kept))
    assert abs(sum(t["effect"] for t in kept) / r["blocks"] - r["mean"]) < 1e-8, key

    def one_side(sign):
        side = sorted(t["p"] / 2 if sign * t["effect"] > 0 else 1 - t["p"] / 2 for t in kept)
        return min(1, (len(kept) - 1) * side[1])

    prob = min(1, 2 * min(one_side(1), one_side(-1)))
    assert math.isclose(prob, r["p"], rel_tol=1e-8, abs_tol=1e-15)
    studies[key] = kept
    contexts[key] = keep(r, "dx site family blocks case ref p q direction")
programs = {}
for r in rows("B | Bulk programs"):
    key = r["family"]
    assert key not in programs and names[key] == r["name"]
    genes = s.assistant65.programs[r["name"]]["genes"]
    programs[key] = dict(name=r["name"], genes=genes)
assert len(programs) == 77 and len(contexts) == 2629 and sum(map(len, studies.values())) <= 12671
print("Data", len(programs), len(contexts), len(studies), len(unique))
print("Contributing contrasts", sum(len(studies[k]) for k in contexts))
print("Sources per program test", max(map(len, studies.values())))
print("Index", list(rows("Index"))[7])
data = dict(release="HiMOHub 69", programs=programs, rows=list(contexts.values()))
for name, obj in [("programs", data), ("sources", {"|".join(k): studies[k] for k in contexts})]:
    target = D / "service" / (name + ".json")
    temp = target.with_suffix(".tmp")
    temp.write_text(json.dumps(obj, allow_nan=False, separators=(",", ":")))
    temp.replace(target)
