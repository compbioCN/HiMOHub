"""Report actual donor counts on the named atlas rows used by compare44."""

from functools import lru_cache
import numpy as np


def install(compare):
    if hasattr(compare, "design47"):
        return
    old_query = compare.query

    @lru_cache(maxsize=80)
    def design(i, by, first, second, population):
        # Called after compare44.query has validated all identifiers and filters.
        meta = compare.service42.registry[i]["fields"][by]
        with np.load(compare.service42.OUT / f"{i}.npz") as codes:
            group = codes[by]
            donor = codes["donor"] if "donor" in codes else None
        with np.load(compare.sc.path(i) / "layout.npz") as layout:
            if population:
                field, index = population.split(":", 1)
                group[layout[field] != int(index)] = 0
            chosen = (group == first + 1) | (group == second + 1)
            tissues = int(np.unique(layout["tissue"][chosen]).size)
            tech = np.unique(layout["modality"][chosen])
            source = compare.sc.info(i)["fields"]["modality"]
            unit = (
                "profiles"
                if len(tech) != 1
                else {"cell": "cells", "nucleus": "nuclei"}.get(
                    source[int(tech[0])]["label"], "profiles"
                )
            )
        mask = [group == first + 1, group == second + 1]
        counts = [int(np.count_nonzero(m)) for m in mask]
        info = dict(unit=unit, sizes=counts, role=meta["role"])
        if donor is None:
            return dict(info, reason="no_ids")
        # Exactly the ID codes used by compare44. Zero is an unlinked profile.
        n = [np.bincount(donor[m], minlength=int(donor.max()) + 1) for m in mask]
        linked = [int(np.count_nonzero(x[1:])) for x in n]
        eligible = [int(np.count_nonzero(x[1:] >= 20)) for x in n]
        shared = int(np.count_nonzero((n[0][1:] > 0) & (n[1][1:] > 0)))
        pairs = int(np.count_nonzero((n[0][1:] >= 20) & (n[1][1:] >= 20)))
        info.update(
            donors=linked,
            unlinked=[int(x[0]) for x in n],
            eligible=eligible,
            overlap=shared,
            pairs=pairs,
        )
        if not any(linked):
            reason = "no_ids"
        elif meta["role"] != "clinical":
            reason = "nonclinical"
        elif tissues > 1 or len(tech) > 1:
            reason = "mixed"
        elif shared and pairs < 3:
            reason = "paired"
        elif not shared and min(eligible) < 3:
            reason = "replicates"
        elif (2 * pairs if shared else sum(eligible)) > 1200:
            reason = "size"
        else:
            reason = "eligible"
        return dict(info, reason=reason)

    def query(q):
        result = old_query(q)
        if q.get("model") or q.get("view", "genes") != "genes":
            return result
        a, b = int(q["a"]), int(q["b"])
        if q.get("reverse", "0") == "1":
            a, b = b, a
        md = design(int(q["id"]), q["by"], a, b, q.get("population", ""))
        # Catch any future disagreement between the descriptive metadata and the model.
        if result["mode"] == "descriptive":
            if md["sizes"] != [result["n1"], result["n2"]]:
                raise ValueError("Group counts changed. Reload the study.")
        return dict(result, design=md)

    compare.design47 = design
    compare.query = query
