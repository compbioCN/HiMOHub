"""Frozen links only. No donor, region or clinical status inferred from names."""

from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import json
import numpy as np

D = Path(__file__).resolve().parent
SOURCES = (
    "units335/mapping.json",
    "coverage347/mapping.json",
    "spatial361/design.json",
    "blocks365/mapping.json",
    "across253/panels.json",
)
PAIRED = ("GEO/GSE206391", "GEO/GSE202011")
CORTEX = "GEO/GSE174647"


class SourceError(Exception):
    pass


def require(condition):
    if not condition:
        raise SourceError("Spatial panel or linkage mismatch.")


def metadata():
    files = {key: (D.parent / key).read_bytes() for key in SOURCES}
    return (
        {k: sha256(v).hexdigest() for k, v in files.items()},
        [json.loads(v) for v in files.values()],
    )


def make(v):
    primary, extra, independent, blocks, panels = v
    study_rows = {}
    for project in (*PAIRED, *independent):
        paired = project in PAIRED
        source = primary if project in primary["studies"] else extra
        records = {k: m for k, m in source["sections"].items() if m["project"] == project}
        meta = source["studies"][project] if paired else independent[project]
        require(len({panels[k] for k in records}) == 1)
        panel = panels[next(iter(records))]
        if paired:
            require(
                len(records) == meta["records"]
                and sum(t["n"] for t in records.values()) == meta["spots"]
            )
            groups = [
                dict(name=dx, case=dx + " · lesional", ref=dx + " · nonlesional", expected=n)
                for dx, n in meta["paired_donors"].items()
            ]
            excluded = [k for k, t in records.items() if t["condition"] == "Healthy"]
        else:
            require(meta["records"].keys() == records.keys() and meta["panel"] == panel)
            for k, s in records.items():
                require(all(s.get(f) == t for f, t in meta["records"][k].items()))
            groups = [
                dict(
                    name=meta["case"],
                    case=meta["case"],
                    ref=meta["control"],
                    expected=meta["donors"],
                )
            ]
            excluded = meta["excluded"]
        assignments = {}
        for g in groups:
            people = []
            for side in ("case", "ref"):
                selected = {k: s["donor"] for k, s in records.items() if s["condition"] == g[side]}
                require(
                    len(selected) > 0
                    and all(selected.values())
                    and not (selected.keys() & assignments.keys())
                )
                assignments.update({k: (g["name"], side) for k in selected})
                people.append(set(selected.values()))
            common = people[0] & people[1]
            if paired:
                require(len(common) == g["expected"])
            else:
                require(not common and list(map(len, people)) == g["expected"])
        require(records.keys() - assignments.keys() == set(excluded))
        if project == CORTEX:
            wells = blocks["wells"]
            require(blocks["project"] == project and wells.keys() == records.keys())
            require(len({v["sample"] for v in records.values()}) == 36)
            for k, s in records.items():
                require(
                    s["sample"]
                    and all(
                        s[f] == wells[k][f]
                        for f in ("donor", "sample", "source", "n", "condition", "slide")
                    )
                )
        n = len(records)
        study_rows[project] = dict(
            project=project,
            paired=paired,
            panel=panel,
            site="Skin" if paired else meta["site"],
            tissue="Skin" if paired else meta["tissue"],
            platform="Visium" if paired else meta["technology"],
            source_url=meta["url"],
            record_type=meta["unit"],
            donor_field=meta["donor_field" if paired else "field"],
            n_records=n,
            n_donors=len({m["donor"] for m in records.values()}),
            spots=sum(t["n"] for t in records.values()),
            records=records,
            assignments=assignments,
            groups=groups,
            n_excluded=len(excluded),
            has_blocks=project == CORTEX,
        )
    require(len(study_rows) == 5 and sum(s["n_records"] for s in study_rows.values()) == 286)
    return study_rows


@lru_cache(maxsize=1)
def registry():
    manifest = json.loads((D / "panels.json").read_bytes())
    signatures, items = metadata()
    require(signatures == manifest["sources"])
    studies = make(items)
    links = {i: project for project, s in studies.items() for i in s["records"]}
    require(len(links) == 286 and links.keys() == manifest["sections"].keys())
    return studies, links, manifest


def ordered(file):
    # Recheck only the feature array on drift. The sparse count matrix is never materialised.
    a = np.load(file, mmap_mode="r", allow_pickle=False)
    require(a.ndim == 1 and a.dtype.kind == "U")
    return sha256(a.tobytes() + a.dtype.str.encode()).hexdigest()


def stamp(file):
    stat = file.stat()
    return [stat.st_size, stat.st_mtime_ns]


def validate(sp, project):
    import across253

    studies, _, manifest = registry()
    entry = studies[project]
    panel = entry["panel"]
    panel_meta = manifest["panels"][panel]
    actual = {k for k, s in sp.META.items() if s["project"] == project}
    require(actual == entry["records"].keys())
    for k, r in entry["records"].items():
        m = sp.META[k]
        require(
            across253.INDEX.get(k) == panel
            and m["id"] == k
            and m["unit"] == "spots"
            and m["genes"] == panel_meta["size"]
            and m["platform"] == entry["platform"]
            and m["tissue"] == entry["tissue"]
            and m["condition"] == r["condition"]
            and m["n"] == r["n"]
            and 0 < m["n"] <= 5000
        )
        path = sp.DATA / k / "genes.npy"
        if stamp(path) != manifest["sections"][k]:
            require(ordered(path) == panel_meta["sha256"])
    return entry


def public(study):
    fields = (
        "project",
        "site",
        "tissue",
        "platform",
        "record_type",
        "donor_field",
        "paired",
        "has_blocks",
        "n_records",
        "n_donors",
        "spots",
        "n_excluded",
        "source_url",
    )
    panel = registry()[2]["panels"][study["panel"]]
    return {**{f: study[f] for f in fields}, "panel_size": panel["size"]}


def catalog(sp):
    result = []
    for project in registry()[0]:
        s = validate(sp, project)
        result.append(
            dict(
                **public(s), ids=sorted(s["records"]), comparisons=[g["name"] for g in s["groups"]]
            )
        )
    return dict(release=394, studies=result)
