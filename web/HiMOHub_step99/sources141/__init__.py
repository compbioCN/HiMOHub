"""Published atlas and case–control project overlap. No inference of donor independence."""

from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode
import hashlib
import json
import re

if __package__ and "." in __package__:
    from ..rank104 import rank104 as registry
else:
    from rank104 import rank104 as registry

HERE = Path(__file__).resolve().parent


@lru_cache(maxsize=1)
def _index():
    data = json.loads((HERE / "index.json").read_text())
    cat = HERE.parents[1] / "HiMOHub_step30/index/catalog.json"
    if hashlib.sha256(cat.read_bytes()).hexdigest() != data["catalog_sha256"]:
        raise ValueError("Source catalogue has changed. Rebuild the source index.")
    entries = data["projects"]
    if (
        len(entries) != 260
        or any(r["id"] != i for i, r in enumerate(entries))
        or len({r["project"] for r in entries}) != 260
        or len({r["source"] for r in entries}) != 240
    ):
        raise ValueError("Invalid atlas project or source index.")
    labels, controls, _ = registry._reference()
    if set(labels) != set(data["aliases"].values()):
        raise ValueError("Disease registry mismatch.")
    atlas, donor = defaultdict(set), defaultdict(list)
    for entry in entries:
        for dx in entry["codes"]:
            atlas[dx].add(entry["id"])
    for m in controls:
        r = entries[m["id"]]
        if (r["project"], r["source"]) != (m["project"], m["source"]):
            raise ValueError("Donor model source mismatch.")
        if m["dx"]:
            donor[m["dx"], m["level"], "" if m["level"] == "all" else m["label"]].append(m)
    data.update(
        atlas=dict(atlas),
        donor=dict(donor),
        names=labels,
        aliases_fold={s.casefold(): k for s, k in data["aliases"].items()},
    )
    return data


def options():
    """Choices for a client. Keep atlas and model tissue dictionaries distinct."""
    index = _index()
    return dict(
        diseases=[
            dict(code=code, short=s, label=index["names"][code][0], zh=index["names"][code][1])
            for s, code in index["aliases"].items()
            if code in index["active"]
        ],
        atlas_sites=sorted(index["atlas_sites"]),
        model_sites=sorted(registry.clinical70.SITES),
        categories=["atlas", "control", "healthy"],
        cells={
            level: sorted({k for dx, lev, k in index["donor"] if level == lev})
            for level in ("class", "subtype")
        },
    )


def _code(name):
    index = _index()
    if isinstance(name, str) and len(name) <= 32:
        if name in index["names"]:
            return name
        match = index["aliases_fold"].get(name.casefold())
        if match:
            return match
    raise ValueError("Select a recognized disease.")


def _side(x, left, right):
    return "both" if x in left and x in right else "left" if x in left else "right"


def _ids(values):
    if not isinstance(values, (tuple, list, set, frozenset)) or len(values) > 260:
        raise ValueError("Select up to 260 study IDs.")
    if any(type(i) is not int or not 0 <= i < 260 for i in values):
        raise ValueError("Invalid study ID.")
    return set(values)


def project_overlap(left_ids, right_ids):
    """Compare two explicit sets of public study IDs. Use actual IDs, never row offsets."""
    projects = _index()["projects"]
    lp, rp = _ids(left_ids), _ids(right_ids)
    ls, rs = ({projects[i]["source"] for i in ids} for ids in (lp, rp))

    def count(ids, groups):
        return dict(projects=len(ids), sources=len(groups))

    d = dict(
        left=count(lp, ls),
        right=count(rp, rs),
        shared=count(lp & rp, ls & rs),
        union=count(lp | rp, ls | rs),
        left_only=count(lp - rp, ls - rs),
        right_only=count(rp - lp, rs - ls),
        rows=[],
    )
    groups = defaultdict(list)
    for i in sorted(lp | rp):
        p = projects[i]
        source = p["source"]
        groups[source].append(i)
        d["rows"].append(
            dict(
                id=i,
                project=p["project"],
                source=source,
                url="/study?id=" + str(i),
                side=_side(i, lp, rp),
                source_side=_side(source, ls, rs),
            )
        )
    d["rows"].sort(key=lambda r: (r["source_side"] != "both", r["source"], r["side"], r["project"]))
    d["groups"] = [
        dict(
            source=s,
            side=_side(s, ls, rs),
            ids=ids,
            cross_database=len({projects[i]["project"].partition("/")[0] for i in ids}) > 1,
        )
        for s, ids in sorted(groups.items())
    ]
    # The flag is at *whole project* resolution even when a particular model is selected.
    # No code, patient-level record, or overlap count of participants is exposed.
    d["linked_pairs"] = [
        dict(
            ids=[i, j],
            cross_source=projects[i]["source"] != projects[j]["source"],
            spans_sides=(i in lp and j in rp) or (j in lp and i in rp),
        )
        for i, j in _index()["linked_projects"]
        if i in lp | rp and j in lp | rp
    ]
    d["shared_source_ids"] = sorted(ls & rs)
    d["shared_project_ids"] = sorted(lp & rp)
    d["status"] = (
        "ok"
        if lp and rp
        else "empty_both"
        if not (lp or rp)
        else "empty_right"
        if lp
        else "empty_left"
    )
    return d


def _tested(gene):
    if not gene:
        return None
    if not re.fullmatch("[A-Za-z0-9_.-]{1,60}", gene):
        raise ValueError("Use one gene symbol.")
    genes, offsets, model, _ = registry.clinical70._effects()
    if gene not in genes:
        raise ValueError("Gene not found in the donor tests.")
    j = genes[gene]
    catalog = registry.clinical70._catalog()[1]
    return {catalog[i]["key"] for i in model[offsets[j] : offsets[j + 1]]}


def query(left, right, *, category="atlas", site="", level="all", cell="", gene=""):
    """Study tag overlap (atlas) or first-arm donor test overlap (control/healthy).

    All donors at level='all' means the matching public whole-profile model only.
    Eligibility is independent of expression direction, nominal P, and adjusted q.
    """
    if not all(isinstance(v, str) for v in (category, site, level, cell, gene)):
        raise ValueError("Expected text query parameters.")
    if category not in ("atlas", "control", "healthy"):
        raise ValueError("Unknown reference definition.")
    a, b = _code(left), _code(right)
    index = _index()
    tests = []
    if category == "atlas":
        if (level, cell, gene) != ("all", "", ""):
            raise ValueError("Atlas project tags do not establish a measured cell type or gene.")
        if site and site not in index["atlas_sites"]:
            raise ValueError("Select an exact atlas tissue.")
        ids = [index["atlas"].get(code, set()) for code in (a, b)]
        if site:
            ids = [p.intersection(index["atlas_sites"][site]) for p in ids]
        d = project_overlap(*ids)
    else:
        if site and site not in registry.clinical70.SITES:
            raise ValueError("Select an exact clinical model site.")
        if (level, cell) != ("all", "") and (
            level not in ("class", "subtype") or (level, cell) not in registry._reference()[2]
        ):
            raise ValueError("Select a valid donor cell class or subtype.")
        if not gene.isascii():
            raise ValueError("Use one gene symbol.")
        gene = gene.upper()
        tested = _tested(gene)
        for code in (a, b):
            tests.append(
                [
                    m
                    for m in index["donor"].get((code, level, cell), ())
                    if (not site or m["site"] == site)
                    and (category != "healthy" or m["ref"].strip().casefold() in registry.HEALTHY)
                    and (tested is None or m["key"] in tested)
                ]
            )
        d = project_overlap(*[{m["id"] for m in rows} for rows in tests])
        by_id = {r["id"]: r for r in d["rows"]}
        for row in d["rows"]:
            row["models"] = []
        for m in sorted(
            {m["key"]: m for rows in tests for m in rows}.values(), key=registry.representative_key
        ):
            row = by_id[m["id"]]
            item = {
                k: m[k]
                for k in ("key", "dx", "case", "ref", "site", "mode", "label", "level", "url")
            }
            if gene:
                item["url"] += "&" + urlencode(dict(gene=gene))
            row["models"].append(item)
        # Count each side's exact tests. A source or project may carry separate
        # models for both diagnoses; never infer that their case labels coincide.
        d["left"]["models"], d["right"]["models"] = map(len, tests)
    d["scope"] = dict(
        left=a, right=b, category=category, site=site, level=level, cell=cell, gene=gene
    )
    for side, code in [("left", a), ("right", b)]:
        label, zh = index["names"][code]
        d[side].update(code=code, label=label, zh=zh)
    return d


def project_rows(d):
    """One export row per project (matched tests are a separate table)."""
    scope = d.get("scope", {})
    for r in d["rows"]:
        yield dict(
            scope, **{k: r[k] for k in ("id", "project", "side", "source", "source_side", "url")}
        )


def model_rows(d):
    """One export row per model, with original comparison labels and direction."""
    for r in d["rows"]:
        for m in r.get("models", ()):
            yield dict(
                d["scope"],
                id=r["id"],
                project=r["project"],
                source=r["source"],
                source_side=r["source_side"],
                **m,
            )
