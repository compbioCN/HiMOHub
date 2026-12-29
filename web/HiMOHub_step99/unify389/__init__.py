"""Project-local, field-scoped donor means for the S384 source audit."""

from pathlib import Path
import math
import subprocess
from collections import defaultdict
from itertools import combinations
import numpy as np
import partial384 as audit

D = Path(__file__).resolve().parent


def _plans(svc, arrays):
    from review48 import display

    catalog = audit._catalog()["matrices"]
    plans = {}
    for k, meta in catalog.items():
        r = svc.INDEX[k]
        if k not in arrays.ARRAYS or r["kind"] != "bk" or k in svc.bulk.tissue274:
            raise RuntimeError("Review array handling before applying the donor audit.")
        for field, spec in meta["fields"].items():
            audit._validate(svc, k, field, meta["idx"])
            report = audit.design(k, field)
            note = meta["annotation"]
            if meta["project"].endswith("GSE236713") and field.startswith("Study contrast"):
                note = "Day 1 samples only. One ambiguous patient code excluded."
            bins = {}
            excluded = {}
            aliases = {}
            for raw, ids in r["fields"][field].items():
                label = display(raw)
                aliases[raw] = label
                bins[label] = defaultdict(list)
                excluded[label] = []
                for j in ids:
                    code = meta["source_codes"][j - 1]
                    if code > 0:
                        bins[label][code].append(j - 1)
                    else:
                        excluded[label].append(j - 1)
                if not bins[label]:
                    raise ValueError("Unresolved donor grouping.")
            for a, b in combinations(bins, 2):
                if set(bins[a]) & set(bins[b]):
                    raise ValueError("Review shared donors before testing.")
            focus = {tuple(group) for pair in spec["focus"] for group in (pair, pair[::-1])}
            choices = {
                (x, y) for x, a in aliases.items() for y, b in aliases.items() if (a, b) in focus
            }
            if len(choices) != len(focus):
                raise ValueError("Ambiguous donor arms.")
            # One corrected field at a time. Other fields and the source index are immutable.
            fixed = {
                a: [i for i in ix if meta["source_codes"][i - 1]]
                for a, ix in r["fields"][field].items()
            }
            shadow = dict(r, fields={**r["fields"], field: fixed}, donors=meta["source_codes"])
            plans[k, field] = dict(
                choices=choices,
                aliases=aliases,
                bins=bins,
                excluded=excluded,
                shadow=shadow,
                note=note,
                report=report,
            )
    if (len(catalog), len(plans), sum(len(q["choices"]) for q in plans.values())) != (11, 30, 64):
        raise RuntimeError("Donor audit scope changed.")
    return plans


def _notice(plan, labels=None):
    report = plan["report"]
    keep = [r for r in report["arms"] if labels is None or r["arm"] in labels]
    rows = []
    for r in keep:
        n = r["source_donors"]
        rows.append(
            r["arm"]
            + " "
            + str(n)
            + (" donor" if n == 1 else " donors")
            + " / "
            + str(r["source_n"])
            + " measurements"
        )
    omit = sum(r["unresolved"] for r in keep)
    if omit:
        rows.append(str(omit) + " without a reliable donor ID excluded")
    return " · ".join(rows) + ". " + plan["note"]


def _records(plan, m, field):
    samples = m["samples"]
    records = []
    info = {}
    for a, bins in plan["bins"].items():
        omitted = [samples[i]["id"] for i in plan["excluded"][a]]
        info[a] = dict(
            unit="donor",
            source_n=sum(map(len, bins.values())) + len(omitted),
            eligible_n=len(bins),
            omitted=omitted,
        )
        for code, ix in bins.items():
            row = dict(id="D%03d" % code, columns=[samples[i]["id"] for i in ix], unit="donor")
            row[field] = a
            records.append((a, row, list(ix)))
    return records, info, plan["report"]["outside_groups"]


def _single(plan, m, field, z):
    if len(z["series"]) != 1 or len(z["series"][0]) != len(m["samples"]):
        raise ValueError("Expected one public profile.")
    x = z["series"][0]
    units = []
    means = []
    for a, row, ix in _records(plan, m, field)[0]:
        valid = [i for i in ix if x[i] is not None and math.isfinite(x[i])]
        row["used"] = [m["samples"][i]["id"] for i in valid]
        means.append(float(np.mean([x[i] for i in valid], dtype=float)) if valid else None)
        units.append(row)
    stats = dict(z["stats"])
    stats["excluded"] = plan["report"]["outside_groups"] + sum(map(len, plan["excluded"].values()))
    stats["note"] = "One mean per donor within each group. Only finite values enter the tests."
    if min(len(v) for v in plan["bins"].values()) < 3:
        stats["reason"] = "A group has fewer than three donors. No group comparison."
    return dict(z, series=[means], units389=units, stats=stats)


def _suffix(result, columns, values):
    """Append design provenance to the existing TSV stream in bounded chunks."""
    name, mime, stream = result

    def chunks():
        header = True
        for block in stream:
            if not block:
                continue
            if not block.endswith(b"\n"):
                raise ValueError("Expected complete TSV records.")
            if header:
                title, _, block = block.partition(b"\n")
                yield title + b"\t" + columns + b"\n"
                header = False
            if block:
                yield block.replace(b"\n", b"\t" + values + b"\n")

    return name, mime, chunks()


def _clip(groups, both):
    return [ix for unit in groups if (ix := [j for j in unit if both[j]])]


def install(cached, arrays):
    import pair275

    if getattr(cached, "unify389", False):
        return
    svc = cached.svc
    bk = svc.bulk
    plans = _plans(svc, arrays)
    keys = {id(svc.INDEX[k]): k for k, f in plans}
    included = set(keys.values())
    old_design, old_corr, old_run = svc.design, svc.correlation, cached.run
    old_records = pair275.records
    old_query, old_export = bk.query, bk.download

    def selected(k, d):
        plan = plans.get((k, d.get("field")))
        return plan if plan and (d.get("a"), d.get("b")) in plan["choices"] else None

    def design(r, d):
        plan = selected(keys.get(id(r)), d)
        if not plan:
            return old_design(r, d)
        a, b = (plan["aliases"][d[t]] for t in ("a", "b"))
        n = [len(plan["bins"][t]) for t in (a, b)]
        if min(n) < 3:
            raise ValueError(
                "%d vs %d donors. At least three donors per group are required." % tuple(n)
            )
        one, two, summary = old_design(plan["shadow"], d)
        if summary["paired"] or summary["missingDonor"] or n != [len(one), len(two)]:
            raise ValueError("Study design differs from the source donor audit.")
        summary.update(
            source389=_notice(plan, (a, b)), omitted389=[len(plan["excluded"][t]) for t in (a, b)]
        )
        return one, two, summary

    def correlation(d, x, one, two, feature):
        plan = selected(d.get("key"), d)
        if not plan:
            return old_corr(d, x, one, two, feature)
        i, j = (int(d.get(f, 0)) - 1 for f in ("x", "y"))
        if min(i, j) < 0 or max(i, j) >= len(x) or i == j:
            return old_corr(d, x, one, two, feature)
        both = np.isfinite(x[[i, j]]).all(axis=0)
        z = old_corr(d, x, _clip(one, both), _clip(two, both), feature)
        return dict(
            z,
            unit389="donors",
            source389=_notice(plan, [plan["aliases"][d[t]] for t in ("a", "b")]),
        )

    def run(d, download):
        k = d.get("key")
        if k not in included:
            return old_run(d, download)
        z = old_run(d, download)
        if d.get("view", "groups") == "groups" and not download:
            units = dict(z["units"])
            blocked = list(z["incompatible"])
            context = dict(z.get("context", {}))
            affected = {}
            for (key, field), plan in plans.items():
                if key != k:
                    continue
                if field not in z["fields"]:
                    raise ValueError("Audited grouping not found.")
                units[field] = {raw: len(plan["bins"][a]) for raw, a in plan["aliases"].items()}
                for a, b in combinations(plan["aliases"], 2):
                    if (a, b) not in plan["choices"]:
                        continue
                    if min(units[field][a], units[field][b]) < 3:
                        blocked.append(
                            [
                                field,
                                a,
                                b,
                                "%d vs %d donors. At least three donors per group are required."
                                % (units[field][a], units[field][b]),
                            ]
                        )
                affected[field] = _notice(plan)
                context[field] = " ".join(filter(None, [context.get(field), affected[field]]))
            return dict(z, units=units, incompatible=blocked, context=context, source389=affected)
        plan = selected(k, d)
        if not plan or not download:
            return z
        a, b = (plan["aliases"][d[t]] for t in ("a", "b"))
        info = [
            "donor mean",
            plan["report"]["project"],
            *(str(len(plan["excluded"][t])) for t in (a, b)),
            plan["note"],
        ]
        return _suffix(
            z,
            b"unit\tproject\texcluded_unlinked1\texcluded_unlinked2\tpopulation_note",
            "\t".join(info).encode(),
        )

    def records(service, k, m, field):
        plan = plans.get((k, field))
        if not plan or service is not svc:
            return old_records(service, k, m, field)
        return _records(plan, m, field)

    def eligible(d):
        if d.get("view") != "trace":
            return None
        key = d.get("key")
        # Preserve the platform's pr… alias and default matrix. Reject a stale key
        # instead of silently combining a different study with the audited bins.
        idx = str(d.get("idx"))
        if key not in included and idx in indices:
            actual = bk.resolve(d)[1]
            if (
                actual in included
                and d.get("field") in audit._catalog()["matrices"][actual]["fields"]
            ):
                if key and key != actual.replace("m", "pr", 1):
                    raise ValueError("Choose the original expression matrix.")
                key = actual
        plan = plans.get((key, d.get("field")))
        if plan and idx != str(plan["report"]["idx"]):
            raise ValueError("Study and matrix differ.")
        return (key, plan)

    indices = {str(svc.INDEX[k]["idx"]) for k in included}

    def query(d):
        k, plan = eligible(d) or (None, None)
        if not plan:
            return old_query(d)
        pair = bool(d.get("gene2", "").strip())
        z = old_query(dict(d, key=k, by275="1") if pair else dict(d, key=k))
        if pair:
            if "by_arm" not in z:
                raise ValueError("Expected group correlations.")
        else:
            z = _single(plan, bk.resolve(d)[2], d["field"], z)
        return dict(z, source389=_notice(plan))

    def export(d):
        k, plan = eligible(d) or (None, None)
        if not plan:
            return old_export(d)
        if d.get("data389") == "assignments":
            # Column audit includes excluded measurements, never a donor ID for unresolved records.
            field = d["field"]
            m = bk.resolve(dict(d, key=k))[2]
            header = [
                "Matrix",
                "Grouping",
                "Group",
                "Sample",
                "Donor",
                "Status",
                "Project",
                "Population note",
            ]
            values = {i: (a, row["id"]) for a, row, ix in _records(plan, m, field)[0] for i in ix}

            def rows():
                for i, s in enumerate(m["samples"]):
                    label, donor = values.get(i, (s.get(field) or "", ""))
                    status = (
                        "eligible"
                        if donor
                        else ("unresolved donor" if label in plan["bins"] else "outside groups")
                    )
                    yield [
                        k,
                        field,
                        label,
                        s["id"],
                        donor,
                        status,
                        plan["report"]["project"],
                        plan["note"],
                    ]

            return (
                "HiMOHub-" + k + "-donor-map.tsv",
                "text/tab-separated-values; charset=utf-8",
                bk.export(header, rows()),
            )
        if d.get("gene2", "").strip():
            base = old_export(dict(d, key=k, by275="1"))
            return _suffix(
                base,
                b"project\tpopulation_note",
                (plan["report"]["project"] + "\t" + plan["note"]).encode(),
            )
        if d.get("data274") == "ranks":
            raise ValueError("Two profiles are required.")
        z = query(d)
        field = d["field"]
        header = [
            "Matrix",
            "Grouping",
            "Group",
            "Unit",
            "ID",
            "Source samples",
            "Sample count",
            "Included samples",
            "Project",
            "Population note",
            "Scale",
            *z["labels"],
        ]
        units = "Mean z score" if d.get("gene", "").startswith("SET.") else plan["report"]["scale"]
        rows = (
            [
                k,
                field,
                s[field],
                "donor",
                s["id"],
                "|".join(s["columns"]),
                len(s["columns"]),
                "|".join(s["used"]),
                plan["report"]["project"],
                plan["note"],
                units,
                value,
            ]
            for s, value in zip(z["units389"], z["series"][0])
        )
        return (
            "HiMOHub-" + k + "-donor-values.tsv",
            "text/tab-separated-values; charset=utf-8",
            bk.export(header, rows),
        )

    svc.design = design
    svc.correlation = correlation
    cached.run = run
    pair275.records = records
    bk.query = query
    bk.download = export
    cached.unify389 = True


def server_patch(src, once):
    marker = "class Handler30(v29.Handler29):"
    return once(src, marker, "import unify389\nunify389.install(cached46,array59)\n" + marker)


def build(out, *, assets=None):
    """Apply after S384. Keep the previous audit disclosure and comparison controls."""
    paths = {}
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, step in [("bk31.js", 384), ("matrix44.js", 326)]:
        src = Path(
            (assets or {}).get(name, D.parents[1] / ("HiMOHub_step%d" % step) / "public" / name)
        )
        target = out / name
        js = src.read_text()

        def edit(old, new):
            nonlocal js
            if js.count(old) != 1:
                raise RuntimeError("Review UI marker " + old)
            js = js.replace(old, new)

        if name == "bk31.js":
            edit("const shown=z.units274||s", "const shown=z.units389||z.units274||s")
            edit(
                "table([z.unassigned275!=null?'ID':z.units274",
                "table([z.source389?'Donor':z.unassigned275!=null?'ID':z.units274",
            )
            edit(
                "z.units274?'Group':group?pretty(group)",
                "(z.units389||z.units274)?'Group':group?pretty(group)",
            )
            edit(
                """$('draw').innerHTML='<div class="bk-plots"><div data-bk="figure">""",
                """$('draw').innerHTML=(z.source389?'<p data-donor389>'+esc(z.source389)+' '+link({...params,data389:'assignments'},'Donor map TSV')+'</p>':'')+'<div class="bk-plots"><div data-bk="figure">""",
            )
            edit("if(dropped)flags.push", "if(dropped&&!z.source389)flags.push")
            old = "Groups without donor IDs use individual measurements. If only some IDs are missing in a group, those samples are excluded."
            edit(old, "'+(z.source389?'Only verified donor IDs are included.':'" + old + "')+'")
        else:
            edit(
                "const note=[c.collapsed?",
                "const note=[(!data.source389?.[c.field]&&c.source389)||'',c.collapsed?",
            )
            edit(
                "find('.m44source').textContent=data.context?",
                """find('.m44source').toggleAttribute('data-donor389',Boolean(data.source389?.[field.value]))
    find('.m44source').textContent=data.context?""",
            )
            marker = "    for(let i=0;i<2;i++){\n     const box=arm(i),label='Group '+(i+1)"
            edit(
                marker,
                """    if(data.source389?.[field.value]){
     const link=document.createElement('a')
     link.textContent='Donor map TSV'
     link.href='/api/bk31/download?'+new URLSearchParams({idx:p.idx,key:p.key,view:'trace',field:field.value,data389:'assignments'})
     find('.m44source').append(' ',link)
    }
"""
                + marker,
            )
        target.write_text(js)
        subprocess.run(["node", "--check", str(target)], check=True)
        paths[name] = target
    return paths
