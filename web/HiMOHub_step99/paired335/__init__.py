"""Verified study-local units and paired medians within one matched spatial panel."""

from pathlib import Path
from functools import wraps, lru_cache
from statistics import median
from collections import defaultdict
from fractions import Fraction
import json, math

D = Path(__file__).resolve().parent
V = D.parents[1] / "HiMOHub_step332/public"
ARMS = ("lesional", "nonlesional")
GROUPS = {
    "GEO/GSE206391": ("Psoriasis", "Atopic dermatitis", "Lichen planus"),
    "GEO/GSE202011": ("Psoriasis", "Psoriatic arthritis"),
}


@lru_cache(1)
def read():
    src = json.loads((D.parent / "units335/mapping.json").read_bytes())
    groups = defaultdict(dict)
    for sid, r in src["sections"].items():
        groups[r["project"]][sid] = r
    return {k: (rows, src["studies"][k]) for k, rows in groups.items()}


def metric(entries, j, kind):
    values = []
    for s in entries:
        r = s["rows"][j]
        if kind == "detection" and r["positive"] is not None:
            if not 0 <= r["positive"] <= s["n"] or s["n"] <= 0:
                raise ValueError("Invalid detection count")
            values.append(Fraction(100 * r["positive"], s["n"]))
        if (
            kind == "moran"
            and r["status"] == "Tested"
            and r["I"] is not None
            and math.isfinite(r["I"])
        ):
            values.append(Fraction(str(r["I"])))
    return len(values), median(values) if values else None


def summarise(project, entries, units):
    def convert(x):
        return None if x is None else float(x)

    result = []
    for disease in GROUPS.get(project, ()):
        by = {k: defaultdict(list) for k in ARMS}
        for s in entries:
            for k in ARMS:
                if s["condition"] == disease + " · " + k:
                    by[k][units[s["id"]]["donor"]].append(s)
        x, y = map(set, by.values())
        common = sorted(x & y)
        if not common:
            continue
        markers = []
        for j, first in enumerate(entries[0]["rows"]):
            marker = dict(gene=first["gene"], details=[])
            for donor in common:
                rec = dict(donor=donor)
                for k in ARMS:
                    rec[k] = [s["id"] for s in by[k][donor]]
                marker["details"].append(rec)
            for name, suffix in [("detection", "pp"), ("moran", "I")]:
                deltas = []
                for rec in marker["details"]:
                    sides = []
                    for k in ARMS:
                        n, v = metric(by[k][rec["donor"]], j, name)
                        rec["n_" + name + "_" + k] = n
                        rec[name + "_" + k] = convert(v)
                        sides.append(v)
                    delta = None
                    if None not in sides:
                        delta = sides[0] - sides[1]
                        deltas.append(delta)
                    rec["delta_" + suffix] = convert(delta)
                marker.update(
                    {
                        "n_" + name: len(deltas),
                        "median_delta_" + suffix: convert(median(deltas)) if deltas else None,
                        name + "_up": sum(d > 0 for d in deltas),
                        name + "_down": sum(d < 0 for d in deltas),
                        name + "_tied": sum(d == 0 for d in deltas),
                    }
                )
            markers.append(marker)
        result.append(
            dict(
                disease=disease,
                n_donors=len(x | y),
                n_pairs=len(common),
                markers=markers,
                **{"n_" + k + "_records": sum(map(len, by[k].values())) for k in ARMS},
            )
        )
    return result


def linked(data):
    project = data["project"]
    source = read().get(project)
    if not source:
        return
    mapping, proof = source
    entries = data["sections"]
    if len(mapping) != len(entries) or {s["id"] for s in entries} != mapping.keys():
        return
    for s in entries:
        r = mapping[s["id"]]
        if (
            s["project"] != project
            or data["tissue"] != r["tissue"]
            or s["condition"] != r["condition"]
            or s["n"] != r["n"]
            or not r["donor"]
        ):
            return
    # No linkage based on title tokens or row position. Never join donors across projects.
    fields = (
        "donor",
        "sample",
        "slide",
        "batch",
        "replicate",
        "region",
        "source",
        "replicate_group",
    )
    return dict(
        records={i: {k: r.get(k) for k in fields} for i, r in mapping.items()},
        unit=proof["unit"],
        sample_type=proof.get("sample_type", ""),
        donor_field=proof["donor_field"],
        groups=summarise(project, entries, mapping),
    )


def install(mod):
    if getattr(mod.related, "_paired335", False):
        return
    previous = mod.related

    @wraps(previous)
    def related(sp, d):
        out = previous(sp, d)
        if check := linked(out):
            out["linked335"] = check
        return out

    related._paired335 = True
    mod.related = related


def server_patch(src, once):
    key = "speed331.install(multi325)"
    return once(src, key, key + "\nimport paired335\npaired335.install(multi325)")


def build(out):
    js = (V / "spatial30.js").read_text()

    def swap(a, b):
        nonlocal js
        assert js.count(a) == 1, a
        js = js.replace(a, b)

    swap(
        " const demo327=guided327",
        """ const opened335=params.get('paired335')==='1'&&job===1&&params.get('id')===key&&view==='expression'&&
       /^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$/.test(gene)&&[...params.keys()].sort().join(',')==='gene,id,paired335,view'
   if(opened335){draft322=gene;open322=true}
   const demo327=guided327""",
    )
    swap(
        "if(demo327)wrap.querySelector('form').requestSubmit()",
        "if(demo327||opened335)wrap.querySelector('form').requestSubmit()",
    )
    swap(
        "if(demo327&&req===1&&wrap.open)more.click()",
        "if((demo327||opened335)&&req===1&&wrap.open)more.click()",
    )
    anchor = "            function render325(){"
    swap(anchor, (D / "paired.js").read_text() + anchor)
    swap(
        "              detail.replaceChildren()\n              summary.innerHTML",
        """              detail.replaceChildren()
              const status335=linked335?describe335(scope)+' · BH within each section':scope.length+' sections · BH within each section · donors may recur'
              summary.innerHTML""",
    )
    swap(
        "'+scope.length+' sections · BH within each section · donors may recur</p>",
        "'+esc(status335)+'</p>",
    )
    swap(
        "<th>Condition</th><th>Positive / total</th>",
        "<th>Condition</th>'+(linked335?'<th>Donor</th>':'')+'<th>Positive / total</th>",
    )
    swap(
        "esc(s.condition)+'</td><td>'+(row.positive",
        "esc(s.condition)+'</td>'+(linked335?'<td>'+esc(linked335.records[s.id].donor)+'</td>':'')+'<td>'+(row.positive",
    )
    swap(
        "'platform','section','condition','unit','gene','total','positive','detected_percent','status','Moran_I','P','BH_q','list_position','section_tests','map']]",
        "'platform','section','condition','unit','gene','total','positive','detected_percent','status','Moran_I','P','BH_q','list_position','section_tests','map',...columns335]]",
    )
    swap(
        "location.origin+url325(s,r.gene)])",
        "location.origin+url325(s,r.gene),...columns335.map(k=>linked335.records[s.id][k])])",
    )
    (out / "spatial30.js").write_text(js)
    (out / "spatial30.css").write_text(
        (V / "spatial30.css").read_text() + "\n" + (D / "paired.css").read_text()
    )
