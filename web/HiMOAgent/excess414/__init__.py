"""Study-specific paired record selection with within-record marginal backgrounds."""

import re
from fractions import Fraction
from functools import wraps
from itertools import product
from statistics import median
import spacepair394
from ask403.response import delta, links
from ask409 import scope, response
from spacepair394.schema import registry, require, SourceError
from limits413 import BLOCK, STUDY, ACTION

METRICS = ("joint_pct", "marginal_product_pct", "excess_pp")
REQUEST = re.compile(
    r"背景|边际|乘积|超出|超额|扣掉|扣除|独立预期|marginal|background|excess|baseline|product of (?:their|the|two)|expected under independence|above expectation",
    re.I,
)


def evaluate(data, name, target):
    require(data["paired"] and not data["unmeasured"])
    group = next(g for g in data["groups"] if g["name"] == name and g["weighting"] == "records")
    rows = {
        r["id"]: r
        for r in data["sections"]
        if r["status"] == "included" and r["comparison"] == name
    }
    points = {}
    for key, r in rows.items():
        n = r["jointly_measured"]
        b = r["both"]
        x = r["x_detected"]
        y = r["y_detected"]
        require(n == r["n_spots"] > 0 and 0 <= b <= min(x, y) <= max(x, y) <= n)
        observed = Fraction(100 * b, n)
        background = Fraction(100 * x * y, n * n)
        points[key] = dict(zip(METRICS, (observed, background, observed - background)))
        require(all(float(points[key][k]) == r[k] for k in METRICS))
    n = group["eligible_pairs"]
    result = dict(
        release=414,
        project=data["project"],
        name=name,
        target=target,
        n=n,
        unit="percentage points",
        metrics={},
        rules=data["rules"],
    )
    for metric in METRICS:
        seen = set()
        values = {}
        audit = []
        for p in group["donors"]:
            if p["status"] != "included":
                continue
            donor = p["donor"]
            require(donor not in values)

            def arm(side):
                m = {}
                for sid in p[side]["ids"]:
                    r = rows[sid]
                    require(sid not in seen and r["donor"] == donor and r["arm"] == side)
                    seen.add(sid)
                    m[sid] = points[sid][metric]
                require(m and float(median(m.values())) == p[side][metric])
                return m

            left, right = arm("case"), arm("ref")
            full = median(left.values()) - median(right.values())
            require(float(full) == p["deltas_pp"][metric])
            opts = [(left[l] - right[r], l, r) for l, r in product(left, right)]
            lo = min(opts, key=lambda a: a[0])
            hi = max(opts, key=lambda a: a[0])
            require(lo[0] <= full <= hi[0])
            values[donor] = full, lo[0], hi[0]

            def link(v):
                number, l, r = v
                mode = "both" if metric == "joint_pct" else "all"
                return dict(
                    case=l,
                    ref=r,
                    delta_pp=float(number),
                    url=links(data, l)[0] + f"#pair402={r}.{mode}.0.0",
                )

            audit.append(dict(donor=donor, full_pp=float(full), low=link(lo), high=link(hi)))
        require(
            seen == rows.keys()
            and target in values
            and len(values) == n == group["metrics"][metric]["n_pairs"]
        )
        observed = median(v[0] for v in values.values())
        require(float(observed) == group["metrics"][metric]["delta_pp"])

        def limits(one):
            low, high = [
                median(t[i] if not one or k == target else t[0] for k, t in values.items())
                for i in (1, 2)
            ]
            require(low <= observed <= high)
            return dict(
                low_pp=float(low),
                high_pp=float(high),
                both_signs=bool(low < 0 < high),
                reverses=bool((observed > 0 and low < 0) or (observed < 0 and high > 0)),
            )

        result["metrics"][metric] = dict(
            full_pp=float(observed), one=limits(True), all=limits(False), donors=audit
        )
    return result


def describe(t, m):
    d = m["target"]
    n = m["n"]
    tags = [
        t("双检出", "Double detection"),
        t("边际乘积", "Marginal product"),
        t("实测减乘积", "Observed minus product"),
    ]

    def bounds(v):
        if v["low_pp"] == v["high_pp"]:
            return delta(v["low_pp"])
        return delta(v["low_pp"]) + t(" 至 ", " to ") + delta(v["high_pp"])

    def line(title, v):
        return (
            title + " " + delta(v["full_pp"]) + " / " + bounds(v["one"]) + " / " + bounds(v["all"])
        )

    ex = m["metrics"]["excess_pp"]
    if ex["one"]["both_signs"]:
        lead = t(
            f"仅改 {d} 的选片，超出部分的组差即可正可负。",
            f"Changing only {d} can yield either sign for the group excess. ",
        )
    elif ex["all"]["both_signs"]:
        lead = t(
            f"只改 {d} 的选片时超出部分的组差未跨零，全组各自选片时可正可负。",
            f"Excess spans both signs only when all donors can vary their records, not with {d} alone. ",
        )
    else:
        lead = t(
            "两种选片范围内，超出部分的组差均未跨零。",
            "Neither range spans both signs for the excess. ",
        )
    head = t(
        f"该病种 {n} 位配对供者，皮损减非皮损，单位为百分点。依次为完整记录 / 只改 {d} / 全组每人两侧各取一条。",
        f"{n} paired donors, lesional minus nonlesional in pp. Full records / only {d} varies / one record per side for every donor. ",
    )
    body = t("。", ". ").join(line(tag, m["metrics"][k]) for tag, k in zip(tags, METRICS))
    end = t(
        "。每条记录内先减乘积，再按供者汇总。各项极值可来自不同记录。背景仅供描述，未做显著性检验。下方选片链接对应个人双检出率。",
        ". Subtract within records before donor summaries. Different records may yield each extreme. This is descriptive, without a significance test. Pair links show the donor’s double detection.",
    )
    return lead + head + body + end


def match(q, h):
    if (
        not isinstance(q, str)
        or len(q) > 340
        or not REQUEST.search(q)
        or BLOCK.search(q)
        or not isinstance(h, (list, tuple))
    ):
        return
    if scope.NEW.match(q) or scope.base.RESET.match(q):
        return
    prior = []
    for r in h[-24:]:
        if not isinstance(r, dict):
            prior = []
            continue
        txt = r.get("question")
        if (
            not isinstance(txt, str)
            or len(txt) > 340
            or scope.NEW.match(txt)
            or scope.base.RESET.match(txt)
        ):
            prior.append(r)
            continue
        if not BLOCK.search(txt) and (
            REQUEST.search(txt) or STUDY.search(txt) and ACTION.search(txt)
        ):
            txt = "换片范围 " + txt
        prior.append({**r, "question": txt})
    s = scope.resolve("换片范围 " + q, prior)
    return (
        s
        if isinstance(s, scope.Donor)
        and not s.issue
        and s.ids
        and s.dx
        and registry()[0][s.project]["paired"]
        else None
    )


def install(a):
    old = a.run
    if getattr(old, "_excess414", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        s = match(question, history) if chart is None else None
        if not s:
            return old(question, online, emit, history, chart)
        import spatial_service30 as sp

        out = response.answer(a, question, history, s, None)
        if not out["records"]:
            return out
        r = out["records"][0]
        if not r["stats"]["choices"]:
            return out
        m = evaluate(spacepair394.query(sp, s.ids[0], *s.genes), s.dx, s.code)
        msg = describe((lambda cn, en: cn if out["scope"]["zh"] else en), m)
        out["result"]["answer"] = r["title"] + " · " + msg
        out["donor409"]["mode"] = "study_marginal_limits"
        r["stats"]["limits414"] = m
        r["finding"] = msg + " " + r["finding"]
        out["result"]["evidence"][0]["text"] = r["finding"]
        if emit:
            emit(
                dict(
                    phase="database",
                    preview=out["result"]["answer"],
                    records=[r],
                    scope=out["scope"],
                    memory=out["memory"],
                )
            )
        return out

    run._excess414 = True
    a.run = run


def server_patch(src, once):
    tag = "import limits413\nlimits413.install(assistant65)"
    return once(src, tag, tag + "\nimport excess414\nexcess414.install(assistant65)")


def build(out, *, assets=None):
    return {}
