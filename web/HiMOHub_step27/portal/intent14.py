"""Conservative fallback for a single bulk module and an explicit action."""

import re


def parse_intent(q):
    mod = re.findall(r"(?<![A-Za-z0-9_])([0-9]{4}_[a-zA-Z_]+_[0-9]+)(?![A-Za-z0-9_])", q)
    acc = re.findall(r"(?<![a-z0-9])(GSE[0-9]+)(?![a-z0-9])", q, re.I)
    t = q.casefold()
    if re.search(
        r"\b(?:not|don.t|never|keep|retain|except for the omission)\b|不要|保留|不去|别去|不排除", t
    ):
        return
    has = lambda w: bool(re.search(w, t))
    if not mod:
        pair = re.findall(r"(?<![a-z0-9])([AB]\d+)(?![a-z0-9])", q, re.I)
        if len(pair) == 1 and not acc and has(r"paired|pairs?|matched|配对|成对|多少对|匹配"):
            return ("pairs", [pair[0]])
        return
    if len(mod) != 1 or len(acc) > 1:
        return
    if has(
        r"\b(?:omit|omitting|omitted|remove|removed|removing|excluding|exclude|excluded|drop|dropping|without|leave out|left out|leaving out)\b|去除|去掉|不考虑|删除|剔除|移除|排除|不计|不含|除去|拿掉|不纳入"
    ):
        if (
            has(
                r"largest|biggest|most (?:participants|patients|samples)|最大|最多|最高样本量|样本量最高"
            )
            and not acc
        ):
            return ("largest", mod)
        if acc:
            return ("omit", mod + acc)
        return
    if acc and has(r"\beffect|estimate|difference|interval|\bci\b|效应|估计|区间|差异"):
        return ("effect", mod + acc)
    if acc:
        return
    if has(
        r"opposite|revers|disagre|counterexample|inconsistent|discordan|反例|相反|反向|异向|反转|逆转|翻转|不一致|other direction"
    ):
        return ("opposite", mod)
    if has(
        r"train|deriv|learn|origin|discover|source|identify|identified|built|generated|出自|来自|来源|训练|发现|建立|构建|最初|定义|源自"
    ):
        return ("source", mod)
    if has(r"\b(?:mean|pool|average|summari[sz]e)\b|平均|汇总|均值"):
        return ("mean", mod)
