"""Within-group rank associations for study expression and score panels."""

from pathlib import Path
from collections import defaultdict
import math
from functools import lru_cache
from threading import BoundedSemaphore
import tissue274
from tissue274 import ranks274

D = Path(__file__).resolve().parent

# Bounded cache of deterministic tests on paired public values only.
# Never cache labels, group choices, adjustments, uploaded files or response objects.
# Transposing axes or reordering observations leaves a two-sided test unchanged.
lock = BoundedSemaphore(2)


@lru_cache(maxsize=128)
def permutation(values):
    with lock:
        return ranks274.test(values)


def association(points):
    if len(points) < 3:
        return {}
    key = min(tuple(sorted((x, y) for x, y in points)), tuple(sorted((y, x) for x, y in points)))
    return permutation(key) or {}


def records(svc, k, m, field):
    samples = m["samples"]
    record = svc.INDEX[k]
    n = record["n"]
    if n != len(samples) or record["kind"] != "bk":
        raise ValueError("Choose a valid expression matrix.")
    if field and field not in m["fields"]:
        raise ValueError("Unknown grouping.")
    arms = m["fields"][field] if field else ["All samples"]
    if not arms or len(arms) != len(set(arms)):
        raise ValueError("Ambiguous grouping.")
    codes = record["donors"] or [None] * n
    groups = {label: [] for label in arms}
    labelled = 0
    for i, row in enumerate(samples):
        label = row.get(field) if field else "All samples"
        if label in groups:
            groups[label].append(i)
            labelled += 1
    if not labelled:
        raise ValueError("No labelled groups.")
    # Use donor labels only if they are in one-to-one correspondence.
    forward = defaultdict(set)
    reverse = defaultdict(set)
    for code, row in zip(codes, samples):
        if code:
            forward[code].add(row.get("donor"))
            reverse[row.get("donor")].add(code)
    match = all(len(g) == 1 for g in (*forward.values(), *reverse.values())) and all(reverse)
    out = []
    arm_info = {}
    for arm, ix in groups.items():
        donor = any(codes[i] for i in ix)
        bins = defaultdict(list)
        skip = []
        for j in ix:
            if donor and not codes[j]:
                skip.append(samples[j]["id"])
                continue
            bins[codes[j] if donor else -j - 1].append(j)
        unit = "donor" if donor else "measurement"
        arm_info[arm] = dict(unit=unit, source_n=len(ix), eligible_n=len(bins), omitted=skip)
        for code, indices in bins.items():
            ident = (
                samples[indices[0]]["id"]
                if not donor
                else next(iter(forward[code]))
                if match
                else "Donor " + str(code)
            )
            sample = dict(id=ident, columns=[samples[i]["id"] for i in indices], unit=unit)
            if field:
                sample[field] = arm
            out.append((arm, sample, indices))
    return out, arm_info, n - labelled


def calculate(svc, k, m, d, z):
    field = d.get("field", "")
    data, info, missing = records(svc, k, m, field)
    if len(z["series"]) != 2 or any(len(v) != len(m["samples"]) for v in z["series"]):
        raise ValueError("Choose two measured profiles.")
    arms = {name: [] for name in info}
    series = [[], []]
    samples = []
    raw = z["series"]
    for arm, sample, ix in data:
        keep = [j for j in ix if all(x[j] is not None and math.isfinite(x[j]) for x in raw)]
        sample["used"] = [m["samples"][j]["id"] for j in keep]
        point = [tissue274.avg(x, keep) for x in raw]
        if keep:
            arms[arm].append(point)
        samples.append(sample)
        for v, f in zip(series, point):
            v.append(f)
    stats = []
    for name, points in arms.items():
        r = dict(arm=name, n=len(points), rho=None, p=None, **info[name])
        r.update(association(points))
        stats.append(r)
    base = {k: z[k] for k in ("labels", "counts")}
    return dict(
        base,
        series=series,
        units274=samples,
        field274=field,
        by_arm=ranks274.adjust(stats),
        unassigned275=missing,
    )


def install(cached):
    svc = cached.svc
    bulk = svc.bulk
    if getattr(bulk, "pair275", False):
        return
    query0 = bulk.query
    download0 = bulk.download

    def enabled(d):
        return (
            d.get("view") == "trace"
            and d.get("by275") == "1"
            and d.get("field") not in bulk.tissue274.get(d.get("key"), {})
        )

    def query(d):
        if not enabled(d):
            return query0(d)
        reg, k, m = bulk.resolve(d)
        if k != d.get("key") or k not in svc.INDEX:
            raise ValueError("Unknown matrix.")
        if not d.get("gene", "").strip() or not d.get("gene2", "").strip():
            raise ValueError("Choose two measured profiles.")
        return calculate(svc, k, m, d, bulk.trace(k, m, d))

    def download(d):
        if not enabled(d):
            return download0(d)
        z = query(d)
        field = z["field274"]
        info = [d["key"], field or "All samples"]
        if d.get("data274") == "ranks":
            fields = [
                "arm",
                "unit",
                "source_n",
                "eligible_n",
                "n",
                "rho",
                "p",
                "holm",
                "exact",
                "trials",
                "extreme",
                "seed",
            ]
            cols = [
                "Matrix",
                "Grouping",
                "X",
                "Y",
                "Test",
                *fields,
                "Unlinked samples omitted",
                "Samples outside groups",
            ]
            rows = (
                [
                    *info,
                    *z["labels"],
                    "Two-sided permutation of |Spearman rho|",
                    *(row.get(col) for col in fields),
                    "|".join(row["omitted"]),
                    z["unassigned275"],
                ]
                for row in z["by_arm"]
            )
            name = "correlations"
        else:
            cols = [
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
                    *info,
                    s.get(field, "All samples"),
                    s["unit"],
                    s["id"],
                    "|".join(s["columns"]),
                    len(s["columns"]),
                    "|".join(s["used"]),
                    *values,
                ]
                for s, values in zip(z["units274"], zip(*z["series"]))
            )
            name = "values"
        return (
            "HiMOHub-" + d["key"] + "-group-" + name + ".tsv",
            "text/tab-separated-values; charset=utf-8",
            bulk.export(cols, rows),
        )

    bulk.query = query
    bulk.download = download
    bulk.pair275 = True


def build(out):
    import subprocess

    base = D.parents[1] / "HiMOHub_step274/public/bk31.js"
    s = base.read_text()

    def edit(a, b):
        nonlocal s
        assert s.count(a) == 1, a
        s = s.replace(a, b)

    edit(
        "function evidence274(z,params,score){",
        (D / "view.js").read_text()
        + """
function evidence274(z,params,score){
 if(z.unassigned275!=null)return evidence275(z,params,score)""",
    )
    edit(
        "!(par.get('mode')==='expression'&&par.get('field')?.includes(' · '))",
        "par.get('pair275')!=='1'&&!(par.get('mode')==='expression'&&par.get('field')?.includes(' · '))",
    )
    edit(
        "if(!before258&&m.strata274?.includes(par.get('field'))){",
        """if(!before258&&par.get('pair275')==='1'&&par.get('key')===k&&
    (!par.has('field')||par.get('field')&&!Object.hasOwn(m.fields,par.get('field'))||!par.get('gene2')?.trim()))
     throw Error('Check the linked group and second profile.')
   if(!before258&&(m.strata274?.includes(par.get('field'))||par.get('pair275')==='1'&&par.get('key')===k)){""",
    )
    edit(
        "gene2:second,field:group}",
        "gene2:second,field:group,...(second&&!m.strata274?.includes(group)?{by275:'1'}:{})}",
    )
    edit(
        """table([z.units274&&shown[0]?.unit==='donor'?'Donor':'Sample',z.units274?'Group':group?pretty(group):'Donor',...z.labels],shown.map((v,i)=>[v.id,v[group||'donor']||(group?'Unlinked':'–'),...z.series.map(a=>a[i])]))""",
        """table([z.unassigned275!=null?'ID':z.units274&&shown[0]?.unit==='donor'?'Donor':'Sample',z.units274?'Group':group?pretty(group):'Donor',...z.labels],shown.map((v,i)=>[v.id,z.unassigned275!=null&&!group?'All samples':v[group||'donor']||(group?'Unlinked':'–'),...z.series.map(a=>a[i])]))""",
    )
    (out / "bk31.js").write_text(s)
    subprocess.run(["node", "--check", out / "bk31.js"], check=True)
