import json
from pathlib import Path

overlay = json.loads(Path(__file__).with_name("donor_overlay.json").read_text())
sepsis = "m1370_092ec6b57592"
revised = set(overlay) | {sepsis}


def apply(index):
    for k, ids in overlay.items():
        r = index[k]
        if r["donors"] == ids:
            continue
        assert not any(r["donors"]) and len(ids) == r["n"] and min(ids) >= 1
        r["donors"] = ids
        r["source"] += " Donor codes matched by GSM accession to study annotations."
    r = index[sepsis]
    bad = [v for a, v in r["fields"]["Disease"].items() if "excluded from analysis" in a]
    if bad:
        assert bad == [[2, 15, 31, 50, 60]]
        r["fields"] = {
            f: {
                a: [c for c in v if c not in bad[0]]
                for a, v in arms.items()
                if set(v) - set(bad[0])
            }
            for f, arms in r["fields"].items()
        }
        r["source"] += (
            " Five samples marked as excluded by the source study are omitted from all predefined groups."
        )


def canonical(k, x, y, paired):
    import hashlib

    def freeze(g):
        return [tuple(sorted(cols)) for cols in g]

    a, b = freeze(x), freeze(y)
    arms = min(sorted(zip(a, b)), sorted(zip(b, a))) if paired else sorted((sorted(a), sorted(b)))
    return hashlib.sha256(json.dumps([k, paired, arms]).encode()).hexdigest()[:24]
