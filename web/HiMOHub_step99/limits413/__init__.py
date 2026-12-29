"""S413. Assess a donor's record choice without dropping other matched donors."""

from fractions import Fraction
from functools import wraps
from itertools import product
from statistics import median
import re
import spacepair394
from spacepair394.schema import require, SourceError, registry
from ask409 import scope, response
from ask403.response import delta, links

STUDY = re.compile(
    r"整项|整个(?:研究|队列|项目|组)|全组|全队列|总体|所有供者|研究(?:结果|结论|方向)|队列(?:方向|结果)|全体|study|cohort|overall|all donors|every donor|whole group",
    re.I,
)
ACTION = re.compile(
    r"方向|变号|改变|结论|翻转|反转|范围|选片|切片|界限|上下限|各选|只换|direction|sign\b|effect|estimate|result|conclusion|reverse|flip|change|choice|bound|range|affect|impact",
    re.I,
)
BLOCK = re.compile(
    r"去掉|排除|去除|剔除|移除|留一|删掉|拿掉|不纳入|删除|drop|discard|without|换病|合并|显著|跨研究|显著|因果|置信区间|exclude|omit|remove|leave.one|adjust|pool|significan|confidence|p[ -]value",
    re.I,
)


def evaluate(data, name, target):
    require(data["paired"] and not data["unmeasured"])
    g = next(k for k in data["groups"] if k["name"] == name and k["weighting"] == "records")
    rows = {
        r["id"]: r
        for r in data["sections"]
        if r["status"] == "included" and r["comparison"] == name
    }
    people = {}
    seen = set()
    audit = []
    for p in g["donors"]:
        if p["status"] != "included":
            continue
        donor = p["donor"]
        require(donor not in people)

        def values(a):
            v = {}
            for sid in p[a]["ids"]:
                r = rows[sid]
                require(
                    sid not in seen
                    and r["donor"] == donor
                    and r["arm"] == a
                    and r["n_spots"] == r["jointly_measured"] > 0
                )
                seen.add(sid)
                v[sid] = Fraction(100 * r["both"], r["jointly_measured"])
            require(v and float(median(v.values())) == p[a]["joint_pct"])
            return v

        left, right = values("case"), values("ref")
        full = median(left.values()) - median(right.values())
        require(float(full) == p["delta_pp"])
        options = [(left[l] - right[r], l, r) for l, r in product(left, right)]
        lo = min(options, key=lambda x: x[0])
        hi = max(options, key=lambda x: x[0])
        require(lo[0] <= full <= hi[0])
        people[donor] = (full, lo[0], hi[0])

        def witness(item):
            v, l, r = item
            url = links(data, l)[0] + "#pair402=" + r + ".both.0.0"
            return dict(case=l, ref=r, delta_pp=float(v), url=url)

        audit.append(
            dict(
                donor=donor,
                case=list(left),
                ref=list(right),
                complete_pp=float(full),
                low=witness(lo),
                high=witness(hi),
                choices=len(options),
            )
        )
    require(
        seen == rows.keys()
        and target in people
        and len(people) == g["metrics"]["joint_pct"]["n_pairs"] == g["eligible_pairs"]
    )
    observed = median(t[0] for t in people.values())
    require(float(observed) == g["metrics"]["joint_pct"]["delta_pp"])

    # The median is nondecreasing in every coordinate. A minimizing/maximizing
    # pair for each free donor therefore attains each endpoint exactly.
    def limits(one):
        low, high = [
            median(t[i] if not one or k == target else t[0] for k, t in people.items())
            for i in [1, 2]
        ]
        require(low <= observed <= high)
        return dict(
            low_pp=float(low),
            high_pp=float(high),
            both_signs=bool(low < 0 < high),
            zero_endpoint=bool(low == 0 or high == 0),
            reverses=bool((observed > 0 and low < 0) or (observed < 0 and high > 0)),
        )

    return dict(
        release=413,
        project=data["project"],
        comparison=name,
        target=target,
        n=len(people),
        full_pp=float(observed),
        one=limits(True),
        all=limits(False),
        donors=audit,
    )


def describe(t, m):
    def span(v):
        lo, hi = delta(v["low_pp"]), delta(v["high_pp"])
        if lo == hi and v["low_pp"] == v["high_pp"]:
            return lo
        return lo + t(" 至 ", " to ") + hi

    n = m["n"]
    d = m["target"]
    if not m["full_pp"]:
        lead = t(
            "完整记录的组差为零，没有可供翻转的原方向。",
            "The full-record median is zero, so there is no initial direction to reverse. ",
        )
    elif m["one"]["reverses"]:
        lead = t(
            "只改变这位供者的选片就可能使全组方向反转。",
            "Changing this donor’s records alone can reverse the group direction. ",
        )
    elif m["all"]["reverses"]:
        lead = t(
            "仅改变这位供者的选片不会反转全组方向，但全组各自选片时可能反转。",
            "This donor alone cannot reverse the group direction. Independent record choices across donors can. ",
        )
    else:
        lead = t(
            "两种选片方式均未出现与完整记录相反的方向。",
            "Neither selection scheme gives the opposite direction. ",
        )
    return (
        lead
        + t(
            f"保留该病种全部 {n} 位配对供者，皮损减同人非皮损的差值中位数为 ",
            f"Across all {n} matched donors in this disease group, the median lesional minus nonlesional difference is ",
        )
        + delta(m["full_pp"])
        + t(" 个百分点。", " pp. ")
        + t(
            f"仅 {d} 两侧各取一条，其余供者保留全部记录，组差为 ",
            f"Select one record per side only for {d}, retaining full summaries for the others, ",
        )
        + span(m["one"])
        + t("，全组每人两侧各取一条时为 ", " pp. One per side for every donor, ")
        + span(m["all"])
        + t(" 个百分点。范围反映选片影响。", " pp. These bounds describe record choice.")
    )


def install(a):
    old = a.run
    if getattr(old, "_limits413", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(question, str)
            and 0 < len(question) <= 360
            and STUDY.search(question)
            and ACTION.search(question)
            and not BLOCK.search(question)
        ):
            s = scope.resolve(question, history)
            if (
                not s
                and history
                and not scope.base.RESET.match(question)
                and not scope.NEW.match(question)
            ):
                s = scope.resolve("换片范围 " + question, history)
            if (
                isinstance(s, scope.Donor)
                and not s.issue
                and s.ids
                and s.dx
                and registry()[0][s.project]["paired"]
            ):
                import spatial_service30 as sp

                out = response.answer(a, question, history, s, None)
                r = out["records"][0] if out["records"] else None
                if r and r["stats"]["choices"]:
                    m = evaluate(spacepair394.query(sp, s.ids[0], *s.genes), s.dx, s.code)
                    msg = describe((lambda cn, en: cn if out["scope"]["zh"] else en), m)
                    out["result"]["answer"] = r["title"] + " · " + msg
                    out["donor409"]["mode"] = "study_record_limits"
                    r["stats"]["limits413"] = m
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
        return old(question, online, emit, history, chart)

    run._limits413 = True
    a.run = run


def server_patch(src, once):
    tag = "import ask409\nask409.install(assistant65)"
    return once(src, tag, tag + "\nimport limits413\nlimits413.install(assistant65)")


def build(out, *, assets=None):
    # The S409 text, figure links and full evidence JSON are already suitable.
    return {}
