"""Rebuild a named single-gene donor branch from explicit user turn references.

History is never a source of model coefficients, studies, rendered replies or URLs.
Only the confirmed user-question path is fed to the existing comparison resolvers.
"""

import re
import free86, precision87
from direction87 import direction87
from context66 import _ordinal, RESET
from privacy import privacy81

PREFIX = re.compile(
    r"^(?:(?:back to|return to|go back to)\s+(?:turn|question|message)\s*#?\s*[0-9]{1,3}|(?:回到|返回|接着|继续)\s*第\s*[0-9零一二三四五六七八九十百]{1,3}\s*(?:轮|问|个问题))\s*(?:[,.:、]\s*|$)",
    re.I,
)


def split(raw, n):
    if not isinstance(raw, str) or len(raw) > 300 or free86.blocked(raw):
        return
    text = free86.normalize(raw)
    if "…" in raw or RESET.search(text):
        return
    pos = PREFIX.match(text)
    if not pos:
        if _ordinal(text) is not None:
            return
        return None, text
    target = _ordinal(pos.group())
    if not target or target >= n:
        return
    q = text[pos.end() :].strip()
    if _ordinal(q) is not None:
        return
    return target, q or ("当前结果" if "第" in text else "Current results")


def prepare(agent, text):
    if len(text) > 130:
        return
    kind = precision87.plan(text)
    p = agent.route(text)
    if not free86.supported(direction87.intent(text)[0]) and not kind:
        return
    if (
        getattr(p, "dropped69", ())
        or getattr(p, "unrecognized69", ())
        or getattr(p, "unsupported_disease", False)
    ):
        return
    if (
        p["accessions"]
        or p["programs"]
        or p["design"]
        or p.subtypes
        or p["probes"]
        or p["spatial"]
        or p["methyl"]
        or p["marker"]
    ):
        return
    if any(len(x) > 1 for x in (p["genes"], p["diseases"], p.tissues, p["populations"])):
        return
    if kind and not (
        free86.reference(text)
        or p["genes"]
        or p["diseases"]
        or p.tissues
        or p["populations"]
        or direction87.intent(text)[1]
    ):
        return ("这些项目有哪些?" if p["zh"] else "Which projects are these?"), kind
    return text, None


def branch(agent, q, history):
    if not history or len(history) > 100:
        return
    if not any(
        PREFIX.match(free86.normalize(x))
        for x in [q] + [r["question"] for r in reversed(history)]
        if len(x) <= 300
    ):
        return
    pos = len(history) + 1
    path = []
    anchor = None
    while pos:
        current = pos == len(history) + 1
        if not current and history[pos - 1].get("reset"):
            return
        raw = q if current else history[pos - 1]["question"]
        part = split(raw, pos)
        if not part:
            return
        target, text = part
        if target and anchor is None:
            anchor = target
        simplified = direction87.intent(text)[0]
        if free86.reference(simplified) and free86.selection(agent, simplified):
            if not anchor or target or current:
                return
            path.append((pos, text, None, text))
            break
        block = prepare(agent, text)
        if not block:
            return
        path.append((pos, *block, text))
        pos = target or pos - 1
    if not pos or not anchor:
        return
    path.reverse()
    trail = [{"question": t[1]} for t in path[:-1]]
    _, prompt, kind, full = path[-1]
    flipped = direction87.resolve(agent, prompt, trail)
    resolved = flipped or free86.resolve(agent, prompt, trail)
    if not resolved or resolved[1] != 1:
        return
    v = resolved[0]
    data = (
        direction87.describe(agent, full, v, history, anchor)
        if flipped
        else free86.answer(agent, full, v, history, anchor)
    )
    if not data:
        return
    if kind:
        data = precision87.render(full, kind, v, data, agent.views71)
    data["version"] = "HiMOAgent 88"
    data["memory"].update(
        from_turn=anchor,
        available=len(history),
        source_turns=[t[0] for t in path[:-1]],
        intent="donor",
        reset=False,
    )
    return data


def install(agent):
    if getattr(agent, "_recall88", False):
        return
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        result = branch(agent, question, history) if chart is None else None
        if not result:
            return old(question, online, emit, history, chart)
        if online and not privacy81.offline(question):
            p = agent.route(question)
            p.update(result["scope"])
            terms = agent.literature_terms(p)
            if emit:
                emit(
                    dict(
                        phase="database", preview=result["result"]["answer"], scope=result["scope"]
                    )
                )
            result["literature"] = (
                free86.search(terms, 5) if terms else dict(status="no_terms", items=[])
            )
        return result

    agent.run = run
    agent._recall88 = True
