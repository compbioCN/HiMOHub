"""Public GEO biopsy subsets. Check exact membership and model units on load."""

from pathlib import Path
from itertools import combinations
import json

D = Path(__file__).resolve().parent
SOURCE = D.parent / "pathology282"


def specs():
    groups = json.loads((SOURCE / "scopes282.json").read_text())
    extra = json.loads((SOURCE / "segments282.json").read_text())
    for k, items in extra.items():
        groups[k].extend(items)
    return groups


def install(cached):
    svc = cached.svc
    bulk = svc.bulk
    if hasattr(svc, "pathgroups282"):
        return
    groups = specs()
    assert set(groups) == {"m1073_700da58c89f0", "m1366_a640176abfc2"}
    tests = paired = new = 0
    for k, items in groups.items():
        r = svc.INDEX[k]
        for t in items:
            f = t["name"]
            arms = t["arms"]
            assert f not in r["fields"] and len(arms) >= 2
            assert f not in bulk.tissue274[k]
            cols = sum(arms.values(), [])
            assert len(cols) == len(set(cols)) and min(cols) > 0 and max(cols) <= r["n"]
            r["fields"][f] = arms
            for a, b in combinations(arms, 2):
                x, y, m = svc.design(r, dict(field=f, a=a, b=b))
                assert not m["missingDonor"] and not m["unmatched"]
                assert bool(m["paired"]) == t["paired"] and min(len(x), len(y)) >= 3
                assert all(
                    sorted(i + 1 for group in g for i in group) == sorted(arms[name])
                    for g, name in [(x, a), (y, b)]
                )
                if t["paired"]:
                    assert k.startswith("m1366_") and len(x) == len(y) == 3
                    assert all(r["donors"][xx[0]] == r["donors"][yy[0]] for xx, yy in zip(x, y))
                    paired += 1
                tests += 1
            new += t["new"]
            svc.scopes270[k].append(t)
            bulk.tissue274[k][f] = t
    assert (tests, paired, new) == (17, 1, 16)
    svc.pathgroups282 = groups
    cards = json.loads((D / "cards.json").read_text())
    assert cards == counts(svc)


def counts(svc):
    cards = {}
    for k, items in specs().items():
        r = svc.INDEX[k]
        cards[k] = {
            t["name"]: {
                a: [len({r["donors"][i - 1] for i in arm}), len(arm)]
                for a, arm in t["arms"].items()
            }
            for t in items
        }
    return cards


def build(out):
    src = (D.parents[1] / "HiMOHub_step278/public/matrix44.js").read_text()
    anchor = "   function reset(){\n    groupContext278(root,form,p,data,field.value,first,second)"
    assert src.count(anchor) == 1
    code = (
        (D / "context.js")
        .read_text()
        .replace("__CARDS282__", (D / "cards.json").read_text().strip())
    )
    src = src.replace(anchor, code + "\n" + anchor + "\n    pathology282()")
    (out / "matrix44.js").write_text(src)
