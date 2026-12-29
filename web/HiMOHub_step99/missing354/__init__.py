"""Explain missing tests only within the frozen, already selected S300 RNA scope."""

from collections import Counter
from functools import lru_cache, wraps
from pathlib import Path
from urllib.parse import urlencode
import gzip, hashlib, json, re

D = Path(__file__).resolve().parent
if __package__ and "." in __package__:
    from .. import rnaeffects300 as db
else:
    import rnaeffects300 as db

# A bare question can inherit only an intact S307 history. Refuse extra genes,
# studies, covariates, comparator edits, uploaded data or a different topic.
ASK = re.compile(r"""(?ix)
  (?:请|能否|帮我|再|那么|那|显示|列出|查看|看一下|看看|还有|还有哪些)?(?:
  (?:哪(?:些|个|几项)(?:研究|项目|队列|比较|模型)?)?(?:为什么|为啥|怎么|为何)?(?:没(?:有)?(?:做|进行)?|无|未|缺少|缺失)(?:可用的?|相应的?|对应的?)?(?:检验|统计检验|比较|差异检验|检验结果|可用结果)(?:的?(?:研究|项目|比较|原因))?(?:呢|吗)?(?:[，, ]*(?:为什么|为何|什么原因))?|
  (?:哪些|哪几项)(?:研究|比较|模型|项目)(?:没有检验结果|没有可用结果|被排除了|没有检验|未检验)(?:[，, ]*(?:为什么|原因呢))?)|
  (?:please\s+)?(?:which\s+(?:studies|comparisons|models|cohorts)\s+(?:were\s+(?:not\s+tested|untested|missing)|had\s+no\s+test(?:s|\s+results?)?|lack(?:ed)?\s+tests?|are\s+missing)|
    (?:show|list)\s+(?:the\s+)?(?:missing|untested)\s+(?:tests|comparisons|studies|models)|
    why\s+(?:(?:is|was)\s+(?:one|this|the)\s+(?:test|comparison)\s+missing|(?:were|are)\s+(?:some|these|those)\s+(?:tests|comparisons|studies)\s+(?:missing|untested|not\s+tested)|no\s+(?:test|result)))
    (?:[, ]+and\s+why)?""")


def requested(q):
    return bool(isinstance(q, str) and len(q) < 130 and ASK.fullmatch(q.strip(" \t!?？。！.")))


@lru_cache(maxsize=1)
def _constants():
    """Only release-matched anonymous summaries, never any user queries."""
    obj = json.loads(gzip.decompress((D / "constant354.json.gz").read_bytes()))
    if obj["release"] != hashlib.sha256(db.INDEX.read_bytes()).hexdigest():
        return {}
    return {tuple(k): v for k, v in obj["comparisons"]}


def _absent(r):
    donor = r["kind"] == "donor"
    observed = [None] * 4
    url = r["url"]
    kind = "comparison"
    if donor:
        reason = "not_listed"
        url += "&" + urlencode(dict(gene=r["gene"]))
        kind = "model"
    elif r["effect_status"] == "unmapped":
        reason = "no_exact_mapping"
    else:
        reason = "unresolved"
        if r["status"] == "no_values":
            reason = "no_finite_arm"
        elif r["status"] == "measured":
            proof = _constants().get(db._key(r), {}).get(r["gene"])
            if (
                proof
                and proof[:2] == [r["design_n1"], r["design_n2"]]
                and r["n1"] >= proof[0]
                and r["n2"] >= proof[1]
            ):
                observed = proof
                reason = "zero_within_arm_variance"
            kind = "expression"
            url = "/assay?" + urlencode(
                dict(
                    idx=r["idx"],
                    key=r["key"],
                    selected=r["key"],
                    mode="expression",
                    field=r["field"],
                    gene=r["gene"],
                )
            )
    entry = {
        k: r[k]
        for k in (
            "gene",
            "disease",
            "site",
            "tissue",
            "kind",
            "study",
            "project",
            "source",
            "source_url",
            "key",
            "field",
            "control",
            "case",
            "ref",
            "test_unit",
            "test_n1",
            "test_n2",
            "scale",
            "bh_tests",
            "status",
            "effect_status",
        )
    }
    entry.update(
        reason=reason,
        link_kind=kind,
        url=url,
        comparison_url=url if donor else r["url"],
        design_n1=r["n1"] if donor else r["design_n1"],
        design_n2=r["n2"] if donor else r["design_n2"],
        finite_measurements_1=None if donor else r["n1"],
        finite_measurements_2=None if donor else r["n2"],
        observed_units_1=observed[0],
        observed_units_2=observed[1],
        constant_1=observed[2],
        constant_2=observed[3],
    )
    return entry


def _matching(s, g):
    dx = s["diseases"][0]
    site = s["sites"][0]
    ref = s["control"]
    result = db.lookup(g, dx, site, "any" if ref == "both" else ref)
    if result["status"] == "unsupported":
        return None
    return [
        r
        for r in result["rows"]
        if (ref != "both" or r["control"] in ("OA", "healthy"))
        and (not s.get("donors") or r["test_unit"] == "donors")
        and (not s.get("only") or r["project"] in s["only"])
        and r["project"] not in s.get("exclude", [])
        and (not s.get("kind") or r["kind"] == s["kind"])
    ]


def coverage(s, records, *, explicit=False):
    """No evidence expansion. Enforce exact row equality with the active results."""
    if (
        s.get("invalid")
        or not 1 <= len(s.get("genes", ())) <= 3
        or len(s.get("sites", ())) != 1
        or len(s.get("diseases", ())) != 1
    ):
        return
    summary = []
    gaps = []
    expected = []
    for gene in s["genes"]:
        if not isinstance(gene, str) or not re.fullmatch("[A-Za-z0-9_][A-Za-z0-9_.-]{0,59}", gene):
            return
        rows = _matching(s, gene)
        if rows is None:
            return
        tested = [r for r in rows if r["effect_status"] == "tested"]
        missing = [_absent(r) for r in rows if r["effect_status"] != "tested"]
        state = (
            "no_design"
            if not rows
            else "no_tests"
            if not tested
            else "partial"
            if missing
            else "complete"
        )
        summary.append(
            dict(
                gene=gene,
                availability=state,
                eligible=len(rows),
                tested=len(tested),
                q_available=sum(r["q"] is not None for r in tested),
                missing=len(missing),
                registered_sources=len({r["source"] for r in rows}),
                tested_sources=len({r["source"] for r in tested}),
                reasons=dict(Counter(r["reason"] for r in missing)),
            )
        )
        gaps.extend(missing)
        expected.extend(tested)
    if expected != [r.get("stats") for r in records]:
        return
    if not explicit and all(v["availability"] == "complete" for v in summary):
        return
    return dict(
        disease=s["diseases"][0],
        site=s["sites"][0],
        control=s["control"],
        assay=s.get("kind") or "all",
        donors_only=bool(s.get("donors")),
        only=s.get("only") or [],
        exclude=s.get("exclude") or [],
        explicit=bool(explicit),
        summary=summary,
        rows=gaps,
    )


def _describe(z, zh):
    def tr(c, e):
        return c if zh else e

    bits = []
    for v in z["summary"]:
        g, good, all_ = v["gene"], v["tested"], v["eligible"]
        if not all_:
            bits.append(
                tr(
                    f"{g} 没有符合筛选条件的比较。",
                    f"No eligible comparison matches the filters for {g}.",
                )
            )
            continue
        pieces = []
        for code, n in v["reasons"].items():
            label = {
                "not_listed": tr("供者原表未列该基因", "absent from the donor result table"),
                "no_exact_mapping": tr("矩阵无精确基因映射", "no exact matrix mapping"),
                "zero_within_arm_variance": tr("两组组内方差均为零", "zero variance in both arms"),
                "no_finite_arm": tr("至少一组没有有效值", "no finite values in an arm"),
                "unresolved": tr("无可用检验，原因未记录", "no test, reason not recorded"),
            }[code]
            from overlap334 import label as short

            projects = list(
                dict.fromkeys(short(r) for r in z["rows"] if r["gene"] == g and r["reason"] == code)
            )
            group = tr("、", ", ").join(projects)
            pieces.append(
                group
                + tr("（", " (")
                + str(n)
                + tr(" 项）", " comparison) " if n == 1 else " comparisons) ")
                + label
            )
        line = tr(
            f"{g} 有 {good}/{all_} 组比较可用", f"{g} had a test in {good} of {all_} comparisons"
        )
        bits.append(
            line
            + tr("。", ".")
            + (tr("", " ") + tr("。", ". ").join(pieces) + tr("。", ".") if pieces else "")
        )
    return (" " if not zh else "").join(bits)


def install(agent):
    if getattr(agent, "_missing354", False):
        return
    import molecule292 as mol, subset307 as sub

    previous = mol.answer
    parse0 = sub.parse

    @wraps(parse0)
    def parse(a, q):
        if requested(q):
            return dict(intent="missing")
        return parse0(a, q)

    @wraps(previous)
    def answer(
        a, q, h, s, mode, version, online, emit, txt, records, follow="", nextstep="", extra=None
    ):
        if version in (300, 307) and extra and extra.get("transcript300"):
            z = coverage(s, records, explicit=requested(q))
            if z:
                extra = dict(extra, missing354=z)
                if z["explicit"]:
                    title = a.dx[z["disease"]]["disease" if s["zh"] else "label"]
                    site = mol.SITE_ZH.get(z["site"], z["site"]) if s["zh"] else z["site"]
                    txt = " · ".join([title, site, _describe(z, s["zh"])])
        return previous(
            a, q, h, s, mode, version, online, emit, txt, records, follow, nextstep, extra
        )

    sub.parse = parse
    mol.answer = answer
    agent._missing354 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import missing354\nmissing354.install(assistant65)\n" + at)


def patch(src):
    def change(old, new):
        nonlocal src
        if src.count(old) != 1:
            raise ValueError("Missing or duplicate S351 anchor " + old)
        src = src.replace(old, new)

    if "function coverage354(" in src:
        raise ValueError("S354 already included")
    a = " function recipe351(d){"
    change(a, (D / "missing.js").read_text() + a)
    change("&&d.transcript300?.checks334", "&&(d.transcript300?.checks334||d.missing354)")
    a = "   if(!rows.length)return {...fields,task:'unavailable'"
    change(
        a,
        "   if(d.missing354&&(!rows.length||d.missing354.explicit))return {...fields,...question354(d)}\n"
        + a,
    )
    a = "   const genes=list('gene'),disease=list('disease')"
    change(
        a,
        "   const genes=d.missing354?.summary.map(r=>r.gene).join(', ')||list('gene'),disease=list('disease')",
    )
    change(
        "['transcript300','review338','space336','space340','skin342','shared348']",
        "['transcript300','review338','space336','space340','skin342','shared348','missing354']",
    )
    a = "   if(!d.records.length)return [...lines,info.model_status]"
    change(a, "   if(d.missing354)lines.push(...summary354(d))\n" + a)
    change(
        "return [...lines,info.model_status].join",
        "return [...lines,info.model_status].filter(Boolean).join",
    )
    change(
        "data.panel88||data.records?.length||papersFound.length",
        "data.panel88||data.records?.length||papersFound.length||data.missing354",
    )
    a = "     bindOverview90(root,data,zh)"
    change(a, "     if(data.missing354)coverage354(root,details,data,tr)\n" + a)
    return src


def build(out, *, assets=None):
    path = (
        Path(assets["agent65.js"]) if assets else D.parents[1] / "HiMOHub_step351/public/agent65.js"
    )
    (Path(out) / "agent65.js").write_text(patch(path.read_text()))
