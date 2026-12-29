"""Join the two existing unpaired results only after verifying nested group membership."""

from functools import lru_cache
import colon304, colon310 as c


@lru_cache(maxsize=1)
def _retained():
    specs = colon304.specs()
    by_name = {v["name"]: v for v in specs}
    if len(by_name) != len(specs) or len(specs) != 10:
        raise ValueError("Unexpected S304 registry.")
    keep = {}
    refs = {}
    for full in specs:
        if full["scope"] != "all":
            continue
        sub = by_name[full["alternate"]]
        if (
            sub["scope"] != "shared"
            or sub["alternate"] != full["name"]
            or any(
                sub[k] != full[k]
                for k in (
                    "segment",
                    "status",
                    "control_status",
                    "case",
                    "ref",
                    "original",
                    "tissue",
                    "common_batches",
                )
            )
        ):
            raise ValueError("Unexpected S304 counterpart.")
        k = (full["segment"], full["original_case"])
        arms = []
        for lab in (full["case"], full["ref"]):
            x, y = map(lambda d: d["arms"][lab], (full, sub))
            selected = set(y)
            f = full["counts"][lab]
            counts = {b: f[b] for b in full["common_batches"]}
            if (
                len(selected) != len(y)
                or selected - set(x)
                or len(x) != len(set(x))
                or counts != sub["counts"][lab]
                or sum(counts.values()) != len(y)
                or sum(f.values()) != len(x)
            ):
                raise ValueError("Measurements are not nested as expected.")
            arms.append((len(x), len(y)))
            if lab == full["ref"]:
                if selected != set(x) or selected != refs.setdefault(k, selected):
                    raise ValueError(
                        "Reference measurements differ. Revalidate the interpretation."
                    )
        if arms[0][0] <= arms[0][1]:
            raise ValueError("No case measurements omitted.")
        if set(full["counts"][full["case"]]) & set(full["counts"][full["ref"]]) != set(
            full["common_batches"]
        ):
            raise ValueError("Shared batch intersection changed.")
        keep[full["name"]] = (sub["name"], tuple(arms), len(full["common_batches"]))
    if len(keep) != 5:
        raise ValueError("Some scope pairs are missing.")
    return keep


def lookup(gene, dx, organ, *, region="", status="", reverse=False):
    """Each element is (all, shared). No model for a difference in effects is fitted."""

    def read(scope):
        return c.lookup(
            gene, dx, organ, region=region, status=status, reverse=reverse, batches=scope
        )

    shared = {v["field"]: v for v in read("shared")}
    matches = []
    for x in read("all"):
        field, members, batches = _retained()[x["field"]]
        y = shared.pop(field)
        arms = members[::-1] if reverse else members
        if any(
            x[k] != y[k]
            for k in (
                "case",
                "ref",
                "segment",
                "status",
                "key",
                "scale",
                "method",
                "gene",
                "tissue",
                "bh_tests",
                "common_batches",
            )
        ):
            raise ValueError("The two estimates do not have matching metadata.")
        if arms != ((x["n1"], y["n1"]), (x["n2"], y["n2"])):
            raise ValueError("The reported sample sizes have changed.")
        for row in (x, y):
            row.update(
                all_n1=x["n1"],
                all_n2=x["n2"],
                shared_n1=y["n1"],
                shared_n2=y["n2"],
                removed_n1=x["n1"] - y["n1"],
                removed_n2=x["n2"] - y["n2"],
                shared_batch_count=batches,
                measurement_subset=True,
                controls_reused=True,
                adjusted_for_batch=False,
                effect_difference_tested=False,
                ci_level=0.95,
                ci_includes_zero=row["lo"] <= 0 <= row["hi"],
                metric="q",
                threshold=0.05,
                passed=row["q"] < 0.05,
            )
            row["url"] += "&color72=q&cut72=0.05"
        matches.append((x, y))
    if shared:
        raise ValueError("There is no full comparison for a restricted result.")
    return matches
