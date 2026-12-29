"""Check shared healthy profiles within the exact disease contrast and project."""

from functools import wraps
from pathlib import Path
import numpy as np
import healthy184, case181

HERE = Path(__file__).resolve().parent


def overlap():
    # Only codes with verified cases and healthy profiles in the same project.
    shared = {}
    for i, row in enumerate(healthy184._ROWS):
        codes = [d for d in row["codes"] if healthy184.coverage(i, d)["matched"]]
        if len(codes) < 2:
            continue
        base = healthy184.mask(i, codes[0])
        prior = np.zeros_like(base)
        for d in codes:
            cases = case181.mask(i, d)
            if not np.array_equal(base, healthy184.mask(i, d)) or (cases & (base | prior)).any():
                raise ValueError(
                    "Different healthy sets or intersecting case sets. Rebuild shared coverage."
                )
            prior |= cases
        shared[i] = tuple(codes)
    return shared


def install(b):
    if hasattr(b, "_shared207"):
        return
    index = overlap()
    old = b.partners

    @wraps(old)
    def compare(d):
        if "shared207" not in d:
            return old(d)
        if (
            str(d["shared207"]) != "1"
            or d.get("group181") != "matched"
            or "batch192" in d
            or "donor188" in d
        ):
            raise ValueError("Control reuse is available for same-project comparisons of profiles.")
        params = {k: v for k, v in d.items() if k != "shared207"}
        current = old(params)
        i = current["id"]
        comparisons = []
        if current["eligible"] and i in index:
            for dx in index[i]:
                if dx == params["dx"]:
                    continue
                # The healthy mask is identical. Only the other disease case arm
                # needs re-evaluation under these tissue, lineage and measurement filters.
                other = old(dict(params, dx=dx, group181="case"))
                data = other["paired172"]
                if data["measured"] > 0:
                    comparisons.append(
                        dict(
                            dx=dx,
                            disease=healthy184.coverage(i, dx)["disease"],
                            cases=data["measured"],
                            both=data["both"],
                        )
                    )
        return dict(current, shared207=comparisons)

    b.partners = compare
    b._shared207 = index


def build(out):
    source = (HERE.parents[1] / "HiMOHub_step192/public/partners30.js").read_text()

    def once(before, after):
        nonlocal source
        if source.count(before) != 1:
            raise ValueError("Check partners30 near " + before)
        source = source.replace(before, after)

    once(
        "...(cohort181?{group181,dx:filter.dx}:{})",
        "...(cohort181?{group181,dx:filter.dx}:{}),...(paired184?{shared207:1}:{})",
    )
    once(
        "   cache.set(id,d)",
        """   if(!Array.isArray(d.shared207)||(!d.eligible&&d.shared207.length)||
       d.shared207.some(z=>!dx[z.dx]||z.dx===filter.dx||typeof z.disease!=='string'||
       !Number.isSafeInteger(z.cases)||z.cases<1||!Number.isSafeInteger(z.both)||z.both<0||z.both>z.cases||
       z.cases+d.groups184.case.paired172.measured+d.groups184.healthy.paired172.measured>cat.studies[id].n)||
       new Set(d.shared207.map(z=>z.dx)).size!==d.shared207.length)throw Error('Invalid shared control scope.')
   cache.set(id,d)""",
    )
    once(
        " const note177=el('p')",
        """ const warning207=el('div')
 chart.after(warning207)
 const note177=el('p')""",
    )
    once(
        "  msg.textContent=note177.textContent=",
        "  warning207.replaceChildren()\n  msg.textContent=note177.textContent=",
    )
    once(
        "   const seen=new Map(rows.map(v=>[v.id,v]))",
        (HERE / "shared.js").read_text() + "   const seen=new Map(rows.map(v=>[v.id,v]))",
    )
    once(
        "       selected_profiles:d?.scope177.profiles,group_source:",
        """       reused_with_disease:arm==='healthy'&&v.eligible?v.shared207.map(a=>a.disease).join(' | '):'',
       shared_healthy_profiles_within_project:arm==='healthy'&&v.eligible?(v.shared207.length?p.measured:0):'',
       other_case_measurements:arm==='healthy'&&v.eligible?v.shared207.map(a=>a.cases).join(' | '):'',
       other_comparison:arm==='healthy'&&v.eligible?v.shared207.map(a=>go207(v,a)).join(' | '):'',
       selected_profiles:d?.scope177.profiles,group_source:""",
    )
    (Path(out) / "partners30.js").write_text(source)
