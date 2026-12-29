"""Project-matched co-detection. Never treat profiles as independent donors."""

from functools import wraps
import healthy184


def install(b):
    if "healthy" in b._strata181:
        return
    healthy184.validate(b, deep=True)
    b._strata181["healthy"] = healthy184
    old = b.partners

    @wraps(old)
    def partners(d):
        if d.get("group181") != "matched":
            return old(d)
        data = {arm: old(dict(d, group181=arm)) for arm in ("case", "healthy")}
        for arm, row in data.items():
            assert row["group181"]["group"] == arm
        eligible = all(v["paired172"]["measured"] > 0 for v in data.values())
        return dict(id=int(d["id"]), groups184=data, eligible=eligible)

    b.partners = partners


def aggregate(rows):
    keep = [r for r in rows if r["eligible"]]
    d = dict(projects=len(rows), ids=[r["id"] for r in keep])
    for arm in ("case", "healthy"):
        d[arm] = {
            key: sum(r["groups184"][arm]["paired172"][key] for r in keep)
            for key in ("measured", "both", "positive_x", "positive_y")
        }
    return d
