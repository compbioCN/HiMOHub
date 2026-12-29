"""Matched GSE174647 only. Sensitivity to median-of-blocks versus median-of-wells."""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache, wraps
import json
from pathlib import Path
from statistics import median

D = Path(__file__).resolve().parent
PROJECT = "GEO/GSE174647"


@lru_cache(maxsize=1)
def index():
    proof = json.loads((D / "mapping.json").read_bytes())
    report = json.loads((D / "census.json").read_bytes())
    if (
        proof["project"] != PROJECT
        or len(proof["wells"]) != 174
        or any(x["total"] != 19456 for x in report.values())
    ):
        raise ValueError("Check cortex provenance")
    return proof, report


def change(left, right):
    if left is None or right is None:
        return "insufficient"
    if left == right == 0:
        return "both_zero"
    if left == 0:
        return "from_zero"
    if right == 0:
        return "to_zero"
    return "reversed" if (left > 0) != (right > 0) else "same_sign"


def augment(data):
    import spatial361

    if data.get("project") != PROJECT or not isinstance(data.get("independent361"), dict):
        return
    proof, census = index()
    cohort = data["independent361"]
    units = (data.get("linked335") or {}).get("records") or {}
    if (
        data.get("panel_size") != 19456
        or data.get("excluded") != 0
        or cohort.get("donors") != [13, 4]
        or cohort.get("panel") != "CTX-016"
        or cohort.get("n") != [156, 18]
        or cohort.get("excluded") != []
        or cohort.get("case") != "Multiple sclerosis"
        or cohort.get("control") != "Control"
    ):
        return
    wells = proof["wells"]
    entries = data.get("sections") or []
    if (
        len(entries) != 174
        or set(s["id"] for s in entries) != wells.keys()
        or set(units) != wells.keys()
    ):
        return
    rows = {}
    for s in entries:
        sid = s["id"]
        item = wells[sid]
        if (
            any(item[k] != units[sid].get(k) for k in ("sample", "donor", "source", "slide"))
            or any(item[k] != s.get(k) for k in ("condition", "n"))
            or not item["sample"]
        ):
            return
        rows[sid] = s
    blocks = []
    people = []
    seen = []
    for person in cohort["people"]:
        groups = defaultdict(list)
        donor = person["donor"]
        for sid in person["records"]:
            entry = wells.get(sid)
            if (
                not entry
                or entry["donor"] != donor
                or entry["condition"]
                != (cohort["case"] if person["arm"] == 0 else cohort["control"])
            ):
                return
            groups[entry["sample"]].append(sid)
            seen.append(sid)
        people.append(dict(donor=donor, arm=person["arm"], records=sorted(groups)))
        for name, ids in sorted(groups.items()):
            one = wells[ids[0]]
            blocks.append(
                dict(
                    donor=donor,
                    block=name,
                    wells=sorted(ids),
                    label=one["raw_label_code"],
                    reused=one["label_shared_by_donors"],
                )
            )
    if (
        sorted(seen) != sorted(wells)
        or len(blocks) != 36
        or len({x["block"] for x in blocks}) != 36
    ):
        return
    if len({p["donor"] for p in people}) != len(people) or len(people) != 17:
        return
    tracks = []
    for i, entry in enumerate(cohort["rows"]):
        result = dict(gene=entry["gene"])
        for metric in ("detection", "moran"):
            per_block = {}
            counts = []
            for block in blocks:
                inputs = []
                for sid in block["wells"]:
                    rec = rows[sid]
                    mark = rec["rows"][i]
                    if mark["gene"] != entry["gene"]:
                        return
                    if metric == "detection" and mark["positive"] is not None:
                        inputs.append(Fraction(100 * mark["positive"], rec["n"]))
                    if metric == "moran" and mark["status"] == "Tested" and mark["I"] is not None:
                        inputs.append(Fraction(str(mark["I"])))
                per_block[block["block"]] = median(inputs) if inputs else None
                counts.append(len(inputs))
            x = spatial361.summarize(per_block, people)
            base = entry[metric]
            # Donor eligibility is unchanged. Each of the four controls has one block.
            if x["n"] != base["n"] or x["medians"][1] != base["medians"][1]:
                return
            x.update(
                block_values=[spatial361.number(v) for v in per_block.values()],
                well_counts=counts,
                change=change(base["delta"], x["delta"]),
            )
            result[metric] = x
        tracks.append(result)
    return dict(
        census=census,
        field=proof["field"],
        block_counts=proof["blocks"],
        reused=proof["reused_labels"],
        groups=blocks,
        people=people,
        rows=tracks,
    )


def install(multi325):
    old = multi325.related
    if getattr(old, "_blocks365", False):
        return

    @wraps(old)
    def related(sp, d):
        data = old(sp, d)
        info = augment(data)
        return dict(data, blocks365=info) if info else data

    related._blocks365 = True
    multi325.related = related


def server_patch(src, once):
    a = "spatial361.install(multi325)"
    return once(src, a, a + "\nimport blocks365\nblocks365.install(multi325)")


def patch(js, css):
    def swap(a, b):
        nonlocal js
        if js.count(a) != 1:
            raise ValueError("Check S361 capture " + a[:80])
        js = js.replace(a, b)

    a = " const entryMoran361=location.hash==='#moran'"
    swap(a, a + "\n const entry365=location.hash")
    a = "              function draw361(){"
    swap(a, (D / "controls.js").read_text() + a)
    swap(
        "const marker=z.rows[idx],x=marker[metric],det=metric==='detection'",
        "const marker=z.rows[idx],x=selected365(idx,metric),det=metric==='detection'",
    )
    a = "const label=metric==='moran'?'#moran':''"
    swap(
        a,
        "show365(diff)\n                const label=useBlocks365?(metric==='moran'?'#blocks-moran':'#blocks'):metric==='moran'?'#moran':''",
    )
    swap(
        "<span>Records used</span><span>Difference if omitted</span>",
        "<span>'+(useBlocks365?'Blocks used':blocks365?'Wells used':'Records used')+'</span><span>Difference if omitted</span>",
    )
    swap(
        "'<span>'+x.used[j]+' / '+p.records.length+'</span><span>'+diff(x.omit_delta[j])",
        "'<span>'+x.used[j]+' / '+(useBlocks365?blocks365.people[j].records.length:p.records.length)+'</span><span>'+diff(x.omit_delta[j])",
    )
    swap(
        """'<div class="sources361">'+links+'</div></details>'""",
        """'<div class="sources361">'+breakdown365(j,x,val)+links+'</div></details>'""",
    )
    swap(
        "'source_records','sample_codes','excluded_record_ids','donor_field','source_url']]",
        "'source_records','sample_codes','excluded_record_ids','donor_field','source_url',...extra365]]",
    )
    swap(
        "                  const x=r[k]\n                  z.people.forEach",
        "                  const x=selected365(i,k)\n                  z.people.forEach",
    )
    swap(
        "labels[p.arm],p.donor,p.records.length,x.used[j],x.values[j],x.omit_delta[j]",
        "labels[p.arm],p.donor,p.records.length,r[k].used[j],x.values[j],x.omit_delta[j]",
    )
    swap(
        "join('sample'),z.excluded.join(';'),z.field,z.url])",
        "join('sample'),z.excluded.join(';'),z.field,z.url,...extend365(i,k,j)])",
    )
    swap(
        "key+'_independent_donors.tsv'",
        "key+(useBlocks365?'_block_donors.tsv':'_independent_donors.tsv')",
    )
    return js, css + "\n" + (D / "style.css").read_text()


def build(out, *, assets=None):
    dest = Path(out)
    dest.mkdir(exist_ok=True, parents=True)
    text = {}
    for k in ("spatial30.js", "spatial30.css"):
        src = (
            Path(assets[k])
            if assets and k in assets
            else D.parents[1] / "HiMOHub_step361" / "public" / k
        )
        text[k] = src.read_text()
    js, css = patch(*text.values())
    paths = {}
    for k, s in zip(text, (js, css)):
        paths[k] = dest / k
        paths[k].write_text(s)
    return paths
