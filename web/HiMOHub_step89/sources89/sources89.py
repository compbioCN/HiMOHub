"""Answer short project follow-ups from the same disease overview contrasts.

Re-run the seed question on the local database. Never use prior answers, links
or numbers as evidence, and never promote a project to an independent cohort.
"""

import re
from context66 import RESET, _ordinal
import free86, scope85, precision87
from quality87 import multi87

rx = free86.rx
COUNT = rx(r"几个|多少|几组|数量|独立|\b(?:how many|independent|counts?)\b")
SOURCE = rx(
    r"数据集|来源|队列|项目|研究|比较|\b(?:cohorts?|projects?|sources?|studies|datasets?|contrasts?)\b"
)
OPPOSITE = rx(
    r"反向|相反|不一致|方向|同向|一致吗|\b(?:opposite|opposing|discordant|disagree|direction\w*|consistent|concordant)\b"
)
SUPPORT = rx(
    r"支持|通过|显著|达标|校正|\b(?:support\w*|significan\w*|pass(?:ed)?|adjusted|correction|evidence)\b"
)
FAIL = rx(
    r"(?:未|没有|没|不)(?:达到|通过|显著)|未达标|不显著|\b(?:not significant|did not pass|failed|non[- ]?significant)\b"
)
SKIP = rx(
    r"排除|互换|反转|倒过|反过|换成|对调|反向比较|原论文|网络|网上|参考文献|重复|疾病机制|药物靶点|去掉|不支持|未校正|原始|样本|供者人数|病例|安慰剂|复现|合并|汇总|总计|缺失|缺少|没测|未测|未检验|病人|患者|治疗|论文|文献|发表|药物|机制|设计|统计方法|相关|血浆|抗体|细胞|蛋白|甲基化|批次|分组|配对|检出|模型比较|下载|\b(?:not support|without|minus|exclude\w*|switch|reverse|treatment|drug|references?|healthy|controls?|dose|published|links?|author\w*|url|citation\w*|journal\w*|biomarker\w*|mechanism\w*|prognos\w*|validation|caus\w*|sample\w*|individuals?|cases?|donors?|patients?|combined|overall|total|raw|nominal|unadjusted|missing|untested|replicat\w*|treatment|change|protocol|paper\w*|literature|pubmed|study design|clinical|spatial|protein\w*|cells?|correlation|download|publications?|pair\w*)\b|[<>≤≥]|\d+(?:\.\d+)?%"
)


def classify(q):
    if (
        not q
        or len(q) > 105
        or free86.blocked(q)
        or RESET.search(q)
        or _ordinal(q) is not None
        or SKIP.search(q)
        or free86.reference(q)
        or scope85.DANGER.search(q)
    ):
        return
    if OPPOSITE.search(q):
        return "opposite"
    if FAIL.search(q):
        return "fail"
    if SUPPORT.search(q):
        return "support"
    if COUNT.search(q) and SOURCE.search(q):
        return "count"
    if SOURCE.search(q) and re.search(r"各自|哪些|分别|哪个|哪几|which|list|what", q, re.I):
        return "list"


def follow(a, text):
    kind = classify(text)
    if not kind:
        return
    p = a.route(text)
    if (
        multi87.simple(p)
        and not p.tissues
        and not p["genes"]
        and not p["populations"]
        and not p["diseases"]
    ):
        return kind


def source_question(a, text):
    if len(text) > 300 or not free86.supported(text):
        return
    p = a.route(text)
    if not multi87.simple(p) or len(p["genes"]) != 1 or not 1 <= len(p["diseases"]) <= 3:
        return
    if (
        p.tissues
        or p["populations"]
        or not p.want_donor
        or p.treatment
        or p.assays
        or free86.reference(text) == "conflict"
    ):
        return
    return p


def resolve(a, q, h):
    if not h:
        return
    kind = follow(a, q)
    if not kind:
        return
    for index in range(len(h) - 1, max(-1, len(h) - 13), -1):
        row = h[index]
        text = free86.normalize(row["question"])
        if not text or row.get("reset") or RESET.search(text):
            return
        p = source_question(a, text)
        if p:
            return kind, p, text, index + 1
        if not follow(a, text):
            return


def group_records(a, p, d):
    # Never mix the representative models with exact per-study chart results.
    codes = p["diseases"]
    names = {a.dx[code][k]: code for code in codes for k in ("label", "disease")}
    groups = {key: [] for key in codes}
    used = set()
    cited = set(d["result"]["ids"])
    for card in d["records"]:
        if card["id"] not in cited:
            continue
        if card["kind"] == "Donor model" and card.get("model"):
            row = card["model"]
            if row["level"] != "all":
                return
            dx = names.get(card.get("disease"))
        elif card["kind"] == "Matched controls":
            row = card["stats"]
            dx = row["disease"]
        else:
            return
        if dx not in groups or (dx, row["key"]) in used:
            return
        used.add((dx, row["key"]))
        groups[dx].append((card, row))
    return groups if used else None


def render(a, d, p, groups, kind, q, index, h):
    zh = bool(re.search("[一-鿿]", q))
    t = lambda z, e: z if zh else e
    gene = p["genes"][0]
    ref = t("健康对照", "Healthy controls") if p.healthy else t("研究参照", "Study references")
    lines = [
        gene
        + " · "
        + ref
        + " · "
        + t("每组来源取一个代表模型。", "One representative model per source group.")
    ]
    evidence = []
    ids = []
    rows = []
    up, down = bool(precision87.UP.search(q)), bool(precision87.DOWN.search(q))

    def names(group):
        return ", ".join(dict.fromkeys(scope85.brief(r["project"]) for _, r in group))

    for code, group in groups.items():
        label = a.dx[code]["disease" if zh else "label"]
        for card, r in group:
            rows.append(card)
        n = len(group)
        if not n:
            lines.append(label + " · " + t("没有匹配的比较。", "No matching comparison."))
            continue
        ns = len({r["source"] or r["project"] for _, r in group})
        if ns != n:
            return
        if kind in ("count", "list"):
            k = len({r["project"] for _, r in group})
            text = t(
                f"{n} 组来源，涉及 {k} 个项目",
                f"{n} source group"
                + ("s" if n != 1 else "")
                + f" across {k} project"
                + ("s" if k != 1 else ""),
            )
            if kind == "list":
                text += " (" + names(group) + ")"
            selected = group
        elif kind == "opposite":
            pos = [x for x in group if x[1]["effect"] > 0]
            neg = [x for x in group if x[1]["effect"] < 0]
            text = t(
                f"{len(pos)} 正向，{len(neg)} 负向", f"{len(pos)} positive, {len(neg)} negative"
            )
            if len(pos) + len(neg) < n:
                text += t(f"，{n - len(pos) - len(neg)} 为零", f", {n - len(pos) - len(neg)} zero")
            selected = group
            if pos and neg:
                if len(pos) == len(neg):
                    text += (
                        t("，正负各半。正向项目为 ", " with equal counts. Positive in ")
                        + names(pos)
                        + t("，负向项目为 ", ", negative in ")
                        + names(neg)
                    )
                else:
                    minority = pos if len(pos) < len(neg) else neg
                    text += t("，与多数方向相反的项目为 ", ", opposing the majority in ") + names(
                        minority
                    )
            else:
                text += t("，未见正负方向并存", ", no opposing signs")
        else:
            select_sign = 1 if up and not down else -1 if down and not up else 0
            selected = [
                (card, r)
                for card, r in group
                if r["q"] is not None
                and (r["q"] >= 0.05 if kind == "fail" else r["q"] < 0.05)
                and (not select_sign or select_sign * r["effect"] > 0)
            ]
            rule = "BH q ≥ 0.05" if kind == "fail" else "BH q < 0.05"
            if select_sign:
                rule += " · " + (t("上调", "higher") if select_sign > 0 else t("下调", "lower"))
            text = (
                t(
                    f"{len(selected)}/{n} 组来源符合条件",
                    f"{len(selected)}/{n} source groups matched",
                )
                + " ("
                + rule
                + ")"
            )
            if selected:
                text += " · " + names(selected)
        lines.append(label + " · " + text + t("。", "."))
        for card, r in selected:
            evidence.append(
                dict(
                    id=card["id"],
                    label=label + " · " + scope85.brief(r["project"]),
                    text=card["finding"],
                    url=card["url"],
                )
            )
            ids.append(card["id"])
    if kind == "count":
        lines.append(
            t("来源分组不能证明供者完全独立。", "Distinct source groups may share donors.")
        )
    if kind == "opposite":
        lines.append(t("方向按效应符号统计。", "Directions reflect effect signs."))
    d["version"] = "HiMOAgent 89"
    d["scope"]["zh"] = zh
    d["records"] = rows
    d["result"] = dict(mode="records", answer=" ".join(lines), next="", evidence=evidence, ids=ids)
    d["memory"].update(
        from_turn=index, source_turns=[index], available=len(h), intent="donor", reset=False
    )
    return d


def install(agent):
    if getattr(agent, "_sources89", False):
        return agent
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and history:
            q = free86.normalize(question)
            task = resolve(agent, q, history)
            if task:
                kind, p, text, index = task
                data = old(text, False, None, (), None)
                groups = group_records(agent, p, data)
                if groups:
                    summary = render(agent, data, p, groups, kind, q, index, history)
                    if summary:
                        return summary
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._sources89 = True
    return agent
