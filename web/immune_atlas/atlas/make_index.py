"""Project-level crosswalk from reference atlas only. Confirm each count against the deployed annotation order."""

from pathlib import Path
import sys, csv, json, collections

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "reference_atlas/release"), str(ROOT / "single_cell")]
from open_atlas import summary
import groups67


def inventory(name):
    with (ROOT / f"single_cell/gene_index/HiMOHub30_{name}.tsv").open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


P = inventory("projects")
G = inventory("groups")
print(len(P), len(G), sum(int(p["cells"]) > 0 and int(p["nuclei"]) > 0 for p in P))
with summary() as db:
    rows = db.execute(
        "select s.project, c.name, c.lineage,s.mode,sum(s.n) from analysis_strata s join analysis_clusters c using(cluster) group by s.project,c.name,c.lineage,s.mode"
    ).fetchall()
assert len(P) == 260
index = {p["project"]: int(p["id"]) for p in P}
subtypes = sorted(set(x[1] for x in rows))
assert len(subtypes) == 176
per = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))
parents = {}
for project, name, lineage, mode, n in rows:
    assert parents.setdefault(name, lineage) == lineage
    per[index[project]][name][("cell", "nucleus").index(mode)] += n
out = []
gs = {(int(r["id"]), r["population"]): int(r["profiles"]) for r in G if r["level"] == "subtype"}
allcounts = [0, 0]
for j, p in enumerate(P):
    assert j == int(p["id"])
    total = [sum(x[k] for x in per[j].values()) for k in (0, 1)]
    assert total == [int(p["cells"]), int(p["nuclei"])]
    packed = []
    for name, (c, n) in per[j].items():
        assert gs.pop((j, name)) == c + n
        packed.extend((subtypes.index(name), c, n))
    allcounts = [a + b for a, b in zip(allcounts, total)]
    out.append([p["project"], p["diseases"], p["tissue"], *total, packed])
assert allcounts == [18770949, 4260858] and not gs
print("Subtypes", len(subtypes), "Projects", len(out), "reference atlas", allcounts)
(HERE / "projects.json").write_text(
    json.dumps({"names": subtypes, "studies": out}, separators=(",", ":"), ensure_ascii=False)
)
