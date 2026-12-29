"""Re-run the public single-gene ranking after each whole-source omission."""

from pathlib import Path
import re

D = Path(__file__).resolve().parent


def rx(s):
    return re.compile(s, re.I)


RANK = rx(
    r"排名|重排|名次|排第|排在|居首|首位|第一|榜首|\b(?:rank(?:s|ed|ing|ings)?|re[- ]?rank(?:ed|ing)?|first|top|lead(?:er|ing)?|position|highest)\b"
)
DROP = rx(
    r"删去|删掉|删除|去掉|移除|剔除|去除|排除|逐来源|按来源|逐个来源|\b(?:drop\w*|exclud\w*|leav\w*|remov\w*|omit\w*|without|per source)\b"
)
AGAIN = rx(
    r"重排|重新排|再排名|排名(?:稳定|稳健|变|如何|还|怎么|会)|名次(?:变|如何|还|怎么|会)|还是第一|仍(?:是|然|为|居|排)|re[- ]?rank|rank(?:ing|ings)? (?:stable|robust|change)|still (?:the )?(?:first|top|rank)"
)
SOURCE = rx(r"来源|\bsources?\b")
CN = rx(
    r"第\s*([零一二三四五六七八九十]|\d{1,3})\s*(?:个|名|项|位|条)?(?:结果|基因|伙伴|相关基因|基因对)?"
)
# Parse only a short question about rank stability. Unknown residual scope
# words, named exclusions and patient attributes stay outside this adapter.
WORDS = rx(
    r"(?<![A-Za-z0-9_.-])(?:re-?rank(?:ing|ed)?|rank(?:s|ing|ed|ings)?|still|the|a|an|it|this|that|of|original|originally|same|its|gene|genes|other|partner|partners|result|hit|one|source|sources|each|at|time|single|per|by|without|after|remov(?:e|ed|ing)|when|what|if|we|you|happens|happen|leave|leaving|left|out|drop(?:s|ped|ping)?|exclud(?:e|ed|ing)|omit(?:s|ted|ting)?|recompute|recalculate|remaining|remain|remains|rest|will|is|are|were|did|does|do|would|could|can|top|best|highest|leader|leading|leads?|hold|keep|keeps|stay|stays|position|number|pair|stable|robust|stability|change|changing|changes|how|show|me|please|leave-one-source-out)(?![A-Za-z0-9_.-])|来源|删除|删去|删掉|去掉|移除|剔除|去除|排除|重新|仍然|再|重排|排序|排名|名次|排在|排第|居首|第一|首位|榜首|最强|还是|仍然|是否|稳健|稳定|变化|结果|这个|基因|伙伴|有没有|会不会|如果|每次|怎样|怎么样|如何|多少|怎么|保持|不变|改变|变成|原来|逐一|逐个|一个|每个|各个|单个|按|还能|依然|最高|列出|展示|看看|试试|[请帮我看下它吗呢在的后时又原会是仍为排逐个每各了还也或就不变有没吗]|[\s,，、:：]"
)


def rewrite(a, q):
    if not isinstance(q, str) or not q or len(q) > 160:
        return
    prefix = PREFIX.match(q)
    text = " ".join(q[prefix.end() if prefix else 0 :].strip(" ?？。.!！").split())
    if not RANK.search(text):
        return
    if not ((DROP.search(text) and SOURCE.search(text)) or AGAIN.search(text)):
        return
    who = []

    def identify(m):
        # The trailing ordinal in "does it still rank first" is the test,
        # not a request to switch a previously chosen partner.
        left = m.string[: m.start()].strip().lower()
        target = left.endswith(
            (
                "仍",
                "还是",
                "仍是",
                "排在",
                "是否",
                "再排",
                "还排",
                "依然",
                "排名",
                "成为",
                "是",
                "排",
                "仍然",
                "依旧",
            )
        ) or re.search(r"(?:rank|still|stay|remain|position|remains|ranks|is it)(?: the)?$", left)
        if not target:
            who.append(m[0])
        return " "

    text = CN.sub(identify, text)
    text = rank182.EN_RANK.sub(identify, text)
    rest = WORDS.sub(" ", text).strip()
    if rest:
        if not rank182.SYMBOL.fullmatch(rest) or rest.upper() not in a.b.sc._GENEMAP:
            return
        who.append(rest.upper())
    if not who and re.search(
        r"\b(?:top|leading|highest)(?:[- ]ranked)? (?:gene|partner|result)|原首位|原榜首",
        text,
        re.I,
    ):
        who.append("first")
    if len(who) > 1:
        return
    return (prefix[0] if prefix else "") + (who[0] if who else "Is it robust?")


def filter_rows(data, direction):
    return [r for r in data["rows"] if not direction or direction * r["r"] > 0]


def examine(b, kw, focus, direction):
    # Each call sorts the eligible vector using the same Step 175 endpoint.
    # Roundoff ties are labelled inside the browser's returned list only.
    full = b.corr(kw)
    rows = filter_rows(full, direction)
    pair = dict(kw, gene=kw["gene"] + "," + focus)
    selected = next((i for i, x in enumerate(rows, 1) if x["gene"] == focus), None)
    first = rows[0] if rows else None
    out = dict(
        projects=full["projects"],
        listed=len(rows),
        url=rank182.url(kw),
        pair_url=rank182.url(pair),
        leader=first["gene"] if first else "",
        leader_r=first["r"] if first else None,
        leaders=sum(abs(r["r"]) == abs(first["r"]) for r in rows) if first else 0,
        rank=selected,
        low=None,
        high=None,
    )
    if selected:
        v = rows[selected - 1]
        ties = [i for i, x in enumerate(rows, 1) if abs(x["r"]) == abs(v["r"])]
        out.update(
            low=min(ties),
            high=max(ties),
            r=v["r"],
            paired=v["projects"],
            status="tied" if len(ties) > 1 else "ranked",
        )
    else:
        result = b.corr(pair)
        n = len(result["points"])
        r = result["rows"][0]["r"] if result["rows"] else None
        reason = (
            "few_seed"
            if full["projects"] < 5
            else "few_pairs"
            if n < 5
            else "coverage"
            if n < full["projects"] * 0.6
            else "variation"
            if r is None
            else "direction"
            if direction and direction * r <= 0
            else "outside"
        )
        out.update(status=reason, r=r, paired=n)
    return out


def rerank(a, spec, chosen):
    b = a.b
    kw = rank182.context(a, spec)
    if not kw or not chosen:
        return
    source, key, _ = chosen
    if not source["code"]:
        return
    basis = rank182.context(a, source)
    if not basis:
        return
    ordered = filter_rows(b.corr(basis), source["direction"])
    partners = [r["gene"] for r in ordered]
    if isinstance(key, int) and 1 <= key <= len(partners):
        focus = partners[key - 1]
    elif isinstance(key, str) and key in partners:
        focus = key
    else:
        return
    ids = b.ids(kw)
    if len(ids) > 64:
        return
    gene = spec["gene"]
    cell = spec["cell"]
    direction = spec["direction"]
    pos = b.parse(kw)[0]
    allowed = set(ids)
    measured = {
        project
        for i, (project, name) in enumerate(b.cl)
        if name == cell and project in allowed and np.isfinite(b.cm[i, pos])
    }
    initial = examine(b, kw, focus, direction)
    if initial["projects"] != len(measured):
        raise ValueError("Seed denominator mismatch")
    sources = list(dict.fromkeys(b.source[i] for i in ids if i in measured))
    result = []
    for source_id in sources:
        dropped = [i for i in ids if b.source[i] == source_id]
        retained = [i for i in ids if b.source[i] != source_id]
        if retained:
            row = examine(b, dict(kw, ids=",".join(map(str, retained))), focus, direction)
        else:
            # Never issue an empty ids query, which would restore all projects.
            row = dict(
                projects=0,
                listed=0,
                status="few_seed",
                paired=0,
                leader="",
                leader_r=None,
                leaders=0,
                url="",
                pair_url="",
                rank=None,
                low=None,
                high=None,
                r=None,
            )
        row.update(
            source=source_id,
            excluded=dropped,
            projects_removed=[b.ROWS[b.S[i]["idx"]]["project"] for i in dropped],
        )
        result.append(row)
    return dict(
        gene=gene,
        partner=focus,
        dx=spec["code"],
        site=spec["site"],
        lineage=cell,
        direction=direction,
        original=initial,
        groups=result,
    )


def report(a, q, h, state):
    spec, chosen, _, turn, branch = state
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 185"
    zh = d["scope"]["zh"]

    def t(en, cn):
        return cn if zh else en

    d["memory"].update(intent="rerank", from_turn=turn, source_turns=[turn], reset=False)
    if branch:
        d["memory"]["branch151"] = True
    if not spec["code"] or (chosen and not chosen[0]["code"]):
        d["result"]["answer"] = t(
            "Select one disease and rank its partners first.",
            "请先限定一个病种，再核查其相关基因排名。",
        )
        return d
    tab = rerank(a, spec, chosen)
    if not tab:
        d["result"]["answer"] = t(
            "Choose a partner from a single-disease ranking.", "请从单病种相关基因列表中选择一项。"
        )
        return d
    code = tab["dx"]
    gene = tab["gene"]
    focus = tab["partner"]
    cell = tab["lineage"]
    site = tab["site"]
    label = " · ".join(
        x
        for x in (
            code,
            t(site, SITES.get(site, site)),
            t(cell, labels124.ZH.get(cell, cell)) or t("All profiles", "全部表达谱"),
        )
        if x
    )
    if tab["direction"]:
        label += " · " + (
            t("Positive", "正相关") if tab["direction"] == 1 else t("Negative", "负相关")
        )
    title = label + " · " + gene + " / " + focus
    d["memory"].update(topic=title)
    d["scope"].update(genes=[gene, focus], diseases=[code], populations=[cell] if cell else [])
    orig = tab["original"]
    groups = tab["groups"]
    viable = [r for r in groups if r["listed"]]
    ranks = [r for r in viable if r["rank"]]
    m = len(viable)
    n = len(groups)
    wins = sum(r["low"] == r["high"] == 1 for r in ranks)
    tied = sum(r["low"] == 1 and r["high"] > 1 for r in ranks)
    tab.update(available=m, unique=wins, tied=tied, listed=len(ranks))
    d["rerank185"] = tab
    if m:
        answer = t(
            f"After omitting each of {n} sources, {m} rankings were available. {focus} ranked first alone in {wins}/{m}",
            f"逐一剔除 {n} 个来源后，{m} 次可排名。{focus} 在其中 {wins}/{m} 次单独居首",
        )
        answer += (
            t(f" and tied for first in {tied}/{m}.", f"，{tied}/{m} 次并列居首。")
            if tied
            else t(".", "。")
        )
        if ranks:
            lo = min(r["low"] for r in ranks)
            hi = max(r["high"] for r in ranks)
            span = str(lo) if lo == hi else f"{lo}–{hi}"
            if lo != hi:
                answer += t(
                    f" It appeared in {len(ranks)} lists at positions {span}.",
                    f"入榜 {len(ranks)} 次，名次范围为 {span}。",
                )
            elif lo != 1:
                answer += t(
                    f" It ranked {lo} in all {len(ranks)} lists containing it.",
                    f"入榜 {len(ranks)} 次，均排在第 {lo} 位。",
                )
        elif m:
            answer += t(" It was absent from every returned list.", "各次返回的名单中均无此基因。")
    else:
        answer = t(
            f"No eligible ranking remained after dropping one source at a time ({n} sources).",
            f"逐一剔除 {n} 个来源后，均未得到符合条件的排名。",
        )
    ineligible = sum(r["status"] in ("few_pairs", "variation", "coverage") for r in viable)
    if ineligible:
        answer += t(
            f" The pair failed coverage or variation criteria in {ineligible} rankings.",
            f"其中 {ineligible} 次该基因对未达到覆盖或变异要求。",
        )
    if n and all(r["projects"] < 5 for r in groups):
        answer += t(
            f" Fewer than five projects retained a {gene} mean each time.",
            f"每次剔除后有 {gene} 均值的项目均不足 5 个。",
        )
    note = t(
        "One omission per source measuring "
        + gene
        + ". Ranks use |r| in the browser list of up to 200. Ties use six decimals.",
        "按测得 " + gene + " 的项目来源逐一剔除。沿用 |r| 前 200 项，保留六位小数判定并列。",
    )
    if orig["rank"]:
        span = (
            str(orig["low"])
            if orig["low"] == orig["high"]
            else str(orig["low"]) + "–" + str(orig["high"])
        )
        detail = t(
            f"Original rank {span}, r = {orig['r']:+.6f} across {orig['paired']} paired projects.",
            f"原排名 {span}，{orig['paired']} 个配对项目，r = {orig['r']:+.6f}。",
        )
    else:
        detail = t("This fixed pair is outside the original list.", "固定基因对未进入原排名。")
    for i, (name, text, link) in enumerate(
        [
            (t("Original ranking", "原排名"), note, orig["url"]),
            (t("Paired means", "项目均值"), detail, orig["pair_url"]),
        ],
        1,
    ):
        d["records"].append(
            dict(id="D" + str(i), kind="Partner ranking", title=name, url=link, finding=text)
        )
    d["result"].update(
        answer=title + " · " + answer,
        mode="records" if m else "no_match",
        ids=["D1", "D2"],
        evidence=[
            dict(id=r["id"], url=r["url"], label=r["title"], text=r["finding"])
            for r in d["records"]
        ],
    )
    return d


def install(assistant65, tissues81):
    global rank182, labels124, PREFIX, guard89, SITES, np
    import rank182, labels124, numpy as np
    from anchor151 import PREFIX
    from guard89 import guard89
    from scope174 import SITES

    if getattr(assistant65, "_rerank185", False):
        return
    prev = assistant65.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None and history:
            q = rewrite(assistant65, question)
            adjusted = None
            for i in range(max(0, len(history) - 100), len(history)):
                item = history[i]
                if not isinstance(item, dict):
                    continue
                raw = item.get("question")
                if not isinstance(raw, str) or not RANK.search(raw[:160]):
                    continue
                alt = rewrite(assistant65, raw)
                if alt:
                    if adjusted is None:
                        adjusted = list(history)
                    adjusted[i] = dict(item, question=alt)
            if q or adjusted:
                state = rank182.follow(assistant65, tissues81, q or question, adjusted or history)
                if state:
                    return (report if q else rank182.answer)(assistant65, question, history, state)
        return prev(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._rerank185 = True


def js(s):
    if "function drawRank185(" in s:
        return s
    spot = " function source165(root,d,zh){"
    call = "   source165(root,data,zh)"
    if s.count(spot) != 1 or s.count(call) != 1:
        raise ValueError("Check source165 adapter")
    return s.replace(spot, (D / "panel.js").read_text() + spot).replace(
        call, call + "\n   drawRank185(root,data,zh)"
    )
