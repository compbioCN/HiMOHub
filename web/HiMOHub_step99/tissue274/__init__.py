"""Stratified plots use exactly the units of the S270 tissue comparison."""

from pathlib import Path
from collections import defaultdict
import math, statistics
from . import ranks274

D = Path(__file__).resolve().parent


def index(svc):
    return {k: {s["name"]: s for s in specs} for k, specs in svc.scopes270.items()}


def units(svc, k, m, spec):
    r = svc.INDEX[k]
    samples = m["samples"]
    if len(samples) != r["n"]:
        raise ValueError("Sample count mismatch.")
    codes = r["donors"] or [None] * r["n"]
    out = []
    field = spec["name"]
    labels = defaultdict(set)
    reverse = defaultdict(set)
    for row, code in zip(samples, codes):
        label = row.get("donor")
        if code and label:
            labels[code].add(label)
            reverse[label].add(code)
    mapped = all(len(v) == 1 for v in list(labels.values()) + list(reverse.values())) and len(
        labels
    ) == len(set(filter(bool, codes)))
    used = set()
    for arm, positions in spec["arms"].items():
        assign = defaultdict(list)
        for n in positions:
            if not 1 <= n <= len(samples) or n in used:
                raise ValueError("Invalid group membership.")
            used.add(n)
            assign[codes[n - 1] or -n].append(n - 1)
        for code, ix in assign.items():
            donor = code > 0
            ident = (
                (next(iter(labels[code])) if mapped else f"Donor {code:02d}")
                if donor
                else samples[ix[0]]["id"]
            )
            out.append(
                (
                    dict(
                        id=ident,
                        columns=[samples[i]["id"] for i in ix],
                        unit="donor" if donor else "measurement",
                        **{field: arm},
                    ),
                    ix,
                    code,
                )
            )
    return out


def avg(x, ix):
    vals = [float(x[i]) for i in ix if x[i] is not None and math.isfinite(x[i])]
    return statistics.fmean(vals) if vals else None


def correlate(samples, field, series, arms):
    out = []
    for label in arms:
        pairs = [
            (a, b)
            for s, a, b in zip(samples, *series)
            if s[field] == label and a is not None and b is not None
        ]
        row = dict(arm=label, n=len(pairs), rho=None, p=None)
        row.update(ranks274.test(pairs) or {})
        out.append(row)
    return ranks274.adjust(out)


def trace(svc, bulk, d, spec):
    from review48 import display

    _, k, m = bulk.resolve(d)
    field = spec["name"]
    if k != d["key"] or field != d["field"]:
        raise ValueError("Choose a valid matrix and group.")
    selections = units(svc, k, m, spec)
    # Supply the full original sample axis to the same test used by other traces.
    shown = {a: display(a) for a in spec["arms"]}
    assignments = {j: shown[a] for a, ids in spec["arms"].items() for j in ids}
    meta = dict(
        m,
        fields={**m["fields"], field: list(shown.values())},
        samples=[
            {**sample, field: assignments.get(j, "")} for j, sample in enumerate(m["samples"], 1)
        ],
    )
    z = bulk.trace(k, meta, d)
    if any(len(v) != len(m["samples"]) for v in z["series"]):
        raise ValueError("Trace size mismatch.")
    stats = z.get("stats")
    if stats:
        stats["note"] = (
            stats["note"].replace("Unlinked samples are excluded from tests.", "").strip()
        )
        stats["out_of_scope"] = stats["excluded"]
        stats["excluded"] = 0
    samples = [dict(s, **{field: shown[s[field]]}) for s, ix, code in selections]
    # Only average jointly observed X/Y. Otherwise a donor could acquire
    # a point whose two coordinates were measured in disjoint specimens.
    included = []
    for s, (_, ix, _) in zip(samples, selections):
        complete = [
            i for i in ix if all(x[i] is not None and math.isfinite(x[i]) for x in z["series"])
        ]
        included.append(complete)
        s["used"] = [m["samples"][i]["id"] for i in complete]
    values = [[avg(x, ix) for ix in included] for x in z["series"]]
    if spec["paired"] and len(values) == 1:
        missing = {code for (_, ix, code), v in zip(selections, values[0]) if v is None}
        for sample, (_, _, code) in zip(samples, selections):
            if code in missing:
                sample["used"] = []
        values[0] = [
            None if code in missing else v for (_, ix, code), v in zip(selections, values[0])
        ]
    # No across-arm correlation on paired, repeated or mixed-group observations.
    for key in ("n", "p", "rho"):
        z.pop(key, None)
    if len(values) == 2:
        z["by_arm"] = correlate(samples, field, values, shown.values())
    return dict(z, series=values, units274=samples, paired274=spec["paired"], field274=field)


def install(cached):
    svc = cached.svc
    bulk = svc.bulk
    if hasattr(bulk, "tissue274"):
        return
    targets = index(svc)
    old = bulk.query
    download0 = bulk.download

    def choice(d):
        if d.get("view") == "trace":
            return targets.get(d.get("key"), {}).get(d.get("field"))

    def query(d):
        spec = choice(d)
        if spec:
            return trace(svc, bulk, d, spec)
        z = old(d)
        if d.get("view", "info") == "info":
            m = z["meta"]
            if m.get("key") in targets:
                z = dict(z, meta=dict(m, strata274=list(targets[m["key"]])))
        return z

    def download(d):
        spec = choice(d)
        if not spec:
            return download0(d)
        z = trace(svc, bulk, d, spec)
        field = z["field274"]
        if d.get("data274") == "ranks":
            if "by_arm" not in z:
                raise ValueError("Two profiles are required.")
            fields = ["arm", "n", "rho", "p", "holm", "exact", "trials", "extreme", "seed"]
            cols = ["Matrix", "Grouping", "X", "Y", "Unit", "Test"] + fields
            rows = (
                [
                    d["key"],
                    field,
                    *z["labels"],
                    z["units274"][0]["unit"],
                    "Two-sided permutation of |Spearman rho|",
                    *(row.get(col) for col in fields),
                ]
                for row in z["by_arm"]
            )
            return (
                "HiMOHub-" + d["key"] + "-spearman.tsv",
                "text/tab-separated-values; charset=utf-8",
                bulk.export(cols, rows),
            )
        columns = [
            "Matrix",
            "Grouping",
            "Group",
            "Unit",
            "ID",
            "Source samples",
            "Sample count",
            "Included samples",
        ] + z["labels"]
        rows = (
            [
                d["key"],
                field,
                s[field],
                s["unit"],
                s["id"],
                "|".join(s["columns"]),
                len(s["columns"]),
                "|".join(s["used"]),
                *values,
            ]
            for s, values in zip(z["units274"], zip(*z["series"]))
        )
        return (
            "HiMOHub-" + d["key"] + "-group-values.tsv",
            "text/tab-separated-values; charset=utf-8",
            bulk.export(columns, rows),
        )

    bulk.tissue274 = targets
    bulk.query = query
    bulk.download = download


def build(out):
    import subprocess

    base = D.parents[1] / "HiMOHub_step270/public/bk31.js"
    s = base.read_text()

    def edit(old, new):
        nonlocal s
        assert s.count(old) == 1, old
        s = s.replace(old, new)

    edit(
        "sel=(id,label,html)=>'<label>'",
        "sel=(id,label,html)=>'<label style=\"min-width:0;max-width:100%\">'",
    )
    edit(
        "...(gene&&gene.length<=80",
        "...(gene&&!(par.get('mode')==='expression'&&par.get('field')?.includes(' · '))&&gene.length<=80",
    )
    edit(
        "function chart(s,v,u,labels,field){",
        (D / "view.js").read_text() + "\nfunction chart(s,v,u,labels,field){",
    )
    edit(
        "choose=()=>sel('group','Group by',opt('','All samples')+Object.entries(m.fields)",
        """choose=()=>sel('group','Group by',opt('','All samples')+
  (['expression','score'].includes(tab)&&m.strata274?.length?'<optgroup label="Within groups">'+m.strata274.map(name=>opt(name,pretty(name))).join('')+'</optgroup>':'')+Object.entries(m.fields)""",
    )
    edit(
        "if(par.has('field')&&Object.hasOwn(m.fields,par.get('field')))group=par.get('field')",
        """if(par.has('field')&&Object.hasOwn(m.fields,par.get('field')))group=par.get('field')
   if(!before258&&m.strata274?.includes(par.get('field'))){
    if(par.get('mode')==='score'){
     const id=par.get('signature')
     if(!/^(0|[1-9][0-9]*)$/.test(id||'')||+id>=m.scores.length)throw Error('Select an available signature.')
     tab='score';set=id
    }
    if(['expression','score'].includes(tab)){
     group=par.get('field')
     second=par.get('gene2')||''
     if(gene.length>128||second.length>128)throw Error('Check the requested feature names.')
    }
   }""",
    )
    edit(
        "  if(tab==='pca'){",
        """  if(tab==='pca'){
   if(m.strata274?.includes(group))group=''""",
    )

    edit(
        "const pair=z.series.length>1,units=score?",
        """const shown=z.units274||s
     const pair=z.series.length>1,units=score?""",
    )
    edit(
        "note(summary+' &nbsp; '+link(params,'Values TSV'))+",
        """evidence274(z,params,score)+note((z.units274?'':summary+' &nbsp; ')+link(params,'Values TSV'))+""",
    )
    edit(
        "table(['Sample',group?pretty(group):'Donor',...z.labels],s.map((v,i)=>",
        """table([z.units274&&shown[0]?.unit==='donor'?'Donor':'Sample',z.units274?'Group':group?pretty(group):'Donor',...z.labels],shown.map((v,i)=>""",
    )
    edit(
        "chart(s,z.series[0],z.series[1],labs,group)",
        "chart(shown,z.series[0],z.series[1],labs,group)",
    )
    edit("{samples:s,values:z.series[0]", "{samples:shown,values:z.series[0]")
    from .switch import sync

    s, compare = sync(s, (D.parents[1] / "HiMOHub_step109/public/matrix44.js").read_text())
    (out / "matrix44.js").write_text(compare)
    subprocess.run(["node", "--check", out / "matrix44.js"], check=True)
    (out / "bk31.js").write_text(s)
    subprocess.run(["node", "--check", out / "bk31.js"], check=True)
