"""Use the study reference in a fully specified disease expression question.
Keep read-only parse results local to one request and never cache chat history.
"""

import re
from contextvars import ContextVar
import free86
from quality87 import multi87

rx = free86.rx
DIRECTION = rx(
    r"差异表达|上调|下调|升高|降低|高表达|低表达|\b(?:elevated|increased|higher|lower|decreased|up[- ]?regulated|down[- ]?regulated|differentially expressed)\b"
)
OTHER = rx(
    r"相比|高于|低于|比较|相对|排除|对比|另一|疗效|对照|正常人|预测|健康|是否.*比|哪(?:个|些)|受体|应答|之间|随访|病程|急性期|亚型|对比|\b(?:between|healthy|normal|controls?|responders?|than|vs|versus|compare|compared|difference between|fold|opposite|which|response|severity|relative|predict|why|where|mechanism|progression|prognosis|both)\b"
)
MODEL = rx(
    r"^(?:有哪些模型|哪些模型|涉及哪些模型|都有哪些模型|有多少个模型|哪几个模型|list (?:the )?(?:eligible )?models|which models|what models are available)[?.!。 ]*$"
)
CACHE = ContextVar("himo_donor_scope88", default=None)


def install(agent):
    if getattr(agent, "_flow88", False):
        return
    ref0, selection0, run0 = free86.reference, free86.selection, agent.run

    def standard(q):
        # Only an explicit cell class + anatomical site + disease + gene is
        # eligible. An intent to compare two specific things always wins.
        if not DIRECTION.search(q) or OTHER.search(q) or not free86.supported(q):
            return ""
        p = agent.route(q)
        if not multi87.simple(p) or not all(
            len(t) == 1 for t in (p["genes"], p["diseases"], p["populations"], p.tissues)
        ):
            return ""
        if (
            p.tissues[0] not in agent.views71.sites
            or p["populations"][0] not in agent.views71.lineages
        ):
            return ""
        return "control"

    def reference(q):
        current = ref0(q)
        if current:
            return current
        cache = CACHE.get()
        if cache is None:
            return standard(q)
        if q not in cache[0]:
            cache[0][q] = standard(q)
        return cache[0][q]

    def selection(a, q, previous=None):
        cache = CACHE.get()
        if cache is None or previous:
            return selection0(a, q, previous)
        if q not in cache[1]:
            cache[1][q] = selection0(a, q)
        parsed = cache[1][q]
        return parsed.copy() if parsed else None

    free86.ASK = rx(free86.ASK.pattern + "|模型|哪些没有|通过校正")
    free86.reference, free86.selection = reference, selection

    def run(question, online=False, emit=None, history=(), chart=None):
        token = CACHE.set(({}, {}))
        try:
            q = free86.normalize(question)
            want = MODEL.fullmatch(q)
            if want and (
                chart
                and chart.get("kind") == "gene"
                or chart is None
                and history
                and free86.resolve(agent, "Which projects are these?", history)
            ):
                prompt = (
                    "这些项目有哪些？" if re.search("[一-鿿]", q) else "Which projects are these?"
                )
                d = run0(prompt, online, emit, history, chart)
                if d.get("view71") and d["memory"].get("intent") in ("donor", "chart"):
                    return d
            return run0(question, online, emit, history, chart)
        finally:
            CACHE.reset(token)

    agent.run = run
    agent._flow88 = True
