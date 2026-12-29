"""Preserve selected comparison axes across short public-data follow-ups."""

from functools import wraps
import re

import molecule292 as mol
import space336
import subset307 as sub
from research68 import blocked
from . import edits, measurements

RESET = re.compile(
    r"^(?:new question|new topic|new chat|start over|reset|新问题|重新开始|换个话题|新话题|重置)[,，:：.。!！?？\s]+",
    re.I,
)
SYNOVIUM = edits.rx(r"滑膜|\bsynovi(?:um|al|a)\b")
SKIN = edits.rx(r"皮肤|\bskin\b")


def _spatial(a, q, h, online, emit):
    router = space336.route
    ids = router.DATA.findall(q.upper())
    if (
        len(ids) == 1
        and ids[0] in router.PROJECTS
        and SYNOVIUM.search(q)
        and not SKIN.search(q)
        and not mol.PROT(q)
        and not mol.METH(q)
        and not re.search(r"治疗|药物|预后|治疗方案|treat|drug|prescrib|prognos", q, re.I)
    ):
        # S335 contains skin sections only. An accession match is insufficient
        # to support a claim about joint tissue in psoriatic arthritis.
        project = ids[0]
        zh = bool(re.search("[一-龥]", q))
        ctx = dict(genes=[], diseases=[], sites=[], accessions=ids, zh=zh, origin=0)
        message = (
            f"{project} 收录的是皮肤空间切片，没有可用于这一比较的滑膜数据。"
            if zh
            else f"The spatial collection for {project} contains skin sections. No synovium data are available for this comparison."
        )
        return mol.answer(a, q, (), ctx, "spatial tissue", 341, False, emit, message, [])
    if RESET.match(q):
        fresh = RESET.sub("", q, count=1)
        request, start = router.resolve(fresh, [])
        if request and not request.needs and request.projects and request.genes and request.disease:
            return space336.respond(a, q, (), request, 0, online, emit)
        return
    if h and any(RESET.match(v.get("question", "")) for v in h[-24:]):
        for i in range(len(h) - 1, max(-1, len(h) - 25), -1):
            text = h[i]["question"]
            if RESET.match(text):
                fresh = RESET.sub("", text, count=1)
                prior = [dict(h[i], question=fresh), *h[i + 1 :]]
                request, start = router.resolve(q, prior)
                if request and start == 1:
                    return space336.respond(a, q, h, request, i + 1, online, emit)
                break
            if h[i].get("reset"):
                break


def _rna(a, q, h, online, emit):
    # Normalize only explicit operations. Preserve the original question for
    # reports and use the source parser to reconstruct every scientific field.
    current = edits.parse(q)
    candidate = sub.GENE.fullmatch(q.strip(" ?？.。!！"))
    old = []
    ops = []
    has_ids = False
    for turn in reversed(h[-24:]):
        text = turn["question"]
        if sub.ACCESSION.search(text):
            has_ids = True
        op = edits.parse(text) if not turn.get("reset") else None
        if op:
            ops.append(op)
        old.append(dict(turn, question=op.text) if op else turn)
        if op and op.healthy:
            old.append(dict(question="healthy controls only"))
        if turn.get("reset") or (not op and mol.RNA(text) and not sub.BULK(text)):
            break
    if not current and not ops and not (candidate and has_ids):
        return
    old.reverse()
    ops.reverse()
    if current:
        ops.append(current)
        # Keep explicit reference changes in temporal order. This normalized
        # history is private to S307. The answer uses the real turn indices.
        if current.healthy:
            old.append(dict(question="healthy controls only"))
    s = sub.state(a, current.text if current else q, old)
    if not s or len(s["sites"]) != 1 or len(s["diseases"]) != 1 or not s.get("genes"):
        return
    s.update(zh=bool(re.search("[一-龥]", q)), origin=len(h))
    for op in ops:
        if op.site:
            s["sites"] = [op.site]
        if op.skin:
            if s["sites"] != ["Skin"] or s["diseases"][0] not in ("AtD", "PsO"):
                return
            s["diseases"] = [op.skin]
    d = measurements.reply(a, q, h, s, emit)
    if d is not None:
        return d
    if not ops or current and current.explain:
        return
    return sub.reply(a, q, h, s, online, emit)


def install(assistant65):
    if getattr(assistant65, "_context341", False):
        return
    old = assistant65.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(question, str)
            and 0 < len(question) <= 256
            and isinstance(history, (list, tuple))
            and not blocked(question)
            and all(
                isinstance(v, dict) and isinstance(v.get("question"), str) for v in history[-24:]
            )
        ):
            d = _spatial(assistant65, question, history, online, emit)
            if d is not None:
                return d
            if history and not sub.RESET(question) and not sub.BLOCK(question):
                d = _rna(assistant65, question, history, online, emit)
                if d is not None:
                    return d
        return old(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._context341 = True
