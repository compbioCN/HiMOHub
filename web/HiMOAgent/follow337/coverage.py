"""Exact joint observation counts within one previously verified response design."""

import math

import array59
import cached46
import donors321
import shared289

from donors321.index import KEY, FIELDS


def compare(previous, current, reverse, site):
    """Return counts only. Each gene can come from any biopsy in the same site scope."""
    before = donors321.lookup(previous, reverse)
    after = donors321.lookup(current, reverse)
    rows = [next((r for r in data["rows"] if r["site"] == site), None) for data in (before, after)]
    if not all(rows):
        return
    first, last = rows
    design = cached46.svc.INDEX[KEY]
    study = next(v for v in shared289._studies() if v["key"] == KEY)
    if shared289.assignment(study, design) != study["assignment"]:
        raise ValueError("Verify GSE20881 donor linkage before comparing genes.")
    values = array59.aggregate(KEY)[0]
    symbols = array59.genes(KEY)[0]
    for row in rows:
        if (
            row["key"] != KEY
            or row["field"] not in FIELDS
            or row["field"] != first["field"]
            or row["gene_row"] < 1
            or symbols[row["gene_row"] - 1] != row["gene"]
        ):
            raise ValueError("GSE20881 feature or site mismatch.")
    measured = [set(), set()]
    all_codes = set()
    for part in ("1", "2"):
        arm = first["group" + part]
        columns = design["fields"][first["field"]][arm]
        ids = {j: design["donors"][j - 1] for j in columns}
        arm_codes = set(ids.values())
        if not all(arm_codes) or arm_codes & all_codes:
            raise ValueError("GSE20881 group assignments require review.")
        all_codes.update(arm_codes)
        for i, row in enumerate(rows):
            valid = {
                code for j, code in ids.items() if math.isfinite(values[row["gene_row"] - 1, j - 1])
            }
            if (
                row["group" + part] != arm
                or len(arm_codes) != row["design_n" + part]
                or len(valid) != row["observed_n" + part]
                or len(ids) != row["biopsies" + part]
            ):
                raise ValueError("GSE20881 response coverage does not match the effect registry.")
            measured[i].update(valid)
    x, y = measured
    return dict(
        project=first["project"],
        site=site,
        unit="donor codes",
        design=len(all_codes),
        previous=first["gene"],
        current=last["gene"],
        previous_url=first["url"],
        current_url=last["url"],
        n_previous=len(x),
        n_current=len(y),
        both=len(x & y),
        previous_only=len(x - y),
        current_only=len(y - x),
        neither=len(all_codes - (x | y)),
    )


def statement(z, zh):
    old, new = z["previous"], z["current"]
    p, n = z["n_previous"], z["n_current"]
    k, u, v = z["both"], z["previous_only"], z["current_only"]
    site = {
        "all": ("全部肠段", "Across sites"),
        "colon": ("结肠", "In the colon"),
        "ileum": ("回肠末端", "In the terminal ileum"),
    }[z["site"]]
    if zh:
        if not p and not n:
            return f"{site[0]}没有供者编码测得 {old} 或 {new}。"
        if not u and not v:
            return f"{site[0]}的 {old} 和 {new} 均来自同一组 {k} 个有测量值的供者编码。"
        if not u:
            return f"{site[0]}共 {n} 个供者编码有 {new} 测量值，覆盖 {old} 有值的全部 {p} 个，另增加 {v} 个。"
        if not v:
            return (
                f"{site[0]}的 {p} 个 {old} 有值供者编码中，{n} 个也有 {new} 测量值，另 {u} 个缺测。"
            )
        return f"{site[0]}有测量值的供者编码从 {old} 的 {p} 个变为 {new} 的 {n} 个。两者共有 {k} 个，仅 {old} 有值 {u} 个，仅 {new} 有值 {v} 个。"
    if not p and not n:
        return f"{site[1]}, neither gene had measured values. "
    if not u and not v:
        return f"{site[1]}, the same {k} donor codes had measurements for {old} and {new}. "
    if not u:
        return f"{site[1]}, the {n} donor codes with {new} measurements include all {p} measured for {old} and {v} more. "
    if not v:
        return f"{site[1]}, {n} of the {p} donor codes measured for {old} also had {new} measurements. The other {u} lacked {new} measurements. "
    return (
        f"{site[1]}, {p} donor codes had {old} measurements and {n} had {new} measurements. "
        f"{k} had both, {u} had only {old}, and {v} had only {new}. "
    )
