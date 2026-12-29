"""An explicit study-control default for otherwise unqualified case-direction questions.

This extension only reuses an accepted single-disease contrast through align105.
There is no fallback from tissue, cell, treatment or project requests.
"""

import re
from functools import lru_cache

DIRECTION = re.compile(
    r"(?:上调|升高|下调|降低|下降|增加|减少|增高|更高|更低|变高|变低)|"
    r"\b(?:higher|lower|elevated|reduced|increase[ds]?|decrease[ds]?|(?:up|down)[ -]?regulate[ds]?|"
    r"(?:express(?:ed|es)?)\s+(?:more|less))\b",
    re.I,
)
FILL = re.compile(
    r"(?:请问|中的|患者|病人|表达量|表达|水平|基因|是否|显著|明显|呈现|在|中|里|有|吗|的|会|了|人群|组织|病例)|"
    r"\b(?:is|was|has|have|are|were|does|do|in|of|among|with|show|shows|the|expression|for|levels?|"
    r"express(?:ion)?|significantly|gene|transcript|tissue|patients?|cases?|people|individuals?|subjects?)\b",
    re.I,
)
END = re.compile(r"[\s.。?!？！，,]+$")
SITE_CN = {
    "Blood": "血液|全血|外周血",
    "Skin": "皮肤",
    "Colon": "结肠",
    "Ileum": "回肠",
    "Lung": "肺部|肺脏|肺",
    "Cortex": "大脑皮层|脑皮质",
    "Kidney": "肾脏|肾",
    "Liver": "肝脏|肝",
    "Synovium": "滑膜",
    "Brain": "大脑|脑",
    "Duodenum": "十二指肠",
}
EXTRA = {
    "CeD": ("coeliac disease",),
    "AD": ("Alzheimer's disease",),
    "PD": ("Parkinson's disease",),
    "CD": ("Crohn’s disease",),
    "AAV": ("ANCA 相关血管炎", "ANCA-associated vasculitis"),
}


@lru_cache(maxsize=512)
def _token(term):
    text = r"\s+".join(map(re.escape, term.split())).replace(r"\-", "[‐‑–—-]")
    return re.compile(r"(?<![a-z0-9])" + text + r"(?![a-z0-9])", re.I)


def install(agent):
    if getattr(agent, "_default107", False):
        return agent
    if not getattr(agent, "_align105", False):
        raise ValueError("Install align105 before default107")
    import free86, agent70, immune69, clinical70, scope85, scoped71
    from sources89 import sources89
    from evidence68 import SYN
    from context66 import RESET

    old = agent.run
    terms = {}
    for code, d in agent.dx.items():
        names = {code, d["label"], d["disease"], *SYN.get(code, ()), *EXTRA.get(code, ())}
        terms[code] = tuple(_token(t) for t in sorted(names, key=len, reverse=True) if t)

    def qualify(question):
        if not isinstance(question, str) or len(question) > 250 or not DIRECTION.search(question):
            return
        q = free86.normalize(question)
        if (
            free86.blocked(q)
            or scope85.DANGER.search(q)
            or scoped71.CLINIC.search(q)
            or free86.reference(q)
            or free86.EXCLUDE.search(q)
        ):
            return
        p = agent.route(q)
        if (
            len(p["genes"]) != 1
            or len(p["diseases"]) != 1
            or p.controls
            or p.healthy
            or p["accessions"]
            or p["programs"]
            or p["populations"]
            or p["probes"]
            or p["marker"]
            or p["spatial"]
            or p["methyl"]
            or p["design"]
            or p.fine
            or p.subtypes
            or p.treatment
            or p.assays
            or p.unsupported_disease
            or p.unknown_program69
            or p.unrecognized69
            or p.clinical70.kind
            or len(p.tissues) > 1
            or immune69.question_type(p)
        ):
            return
        # Accept only a complete recognised gene + diagnosis and a single
        # direction. An unparsed qualifier cannot be silently discarded.
        text = RESET.sub(" ", q)
        text, hits = _token(p["genes"][0]).subn(" ", text)
        if hits != 1:
            return
        for pattern in terms[p["diseases"][0]]:
            text, n = pattern.subn(" ", text)
            if n:
                break
        if n != 1:
            return
        text, m = DIRECTION.subn(" ", text)
        if m != 1:
            return
        if p.tissues:
            site = p.tissues[0]
            if site not in clinical70.SITES:
                return
            text, n = _token(site.replace("_", " ")).subn(" ", text)
            if not n and site in SITE_CN:
                text, n = re.subn(SITE_CN[site], " ", text)
            if n != 1:
                return
        if FILL.sub(" ", text).strip(" \n\t?!。？，!, ."):
            return
        if p["zh"]:
            explicit = DIRECTION.sub(lambda m: "相较研究对照" + m[0], q, count=1)
        else:
            explicit = END.sub("", q) + " versus study controls?"
        t = agent.route(explicit)
        if (
            not t.want_donor
            or not t.controls
            or t.healthy
            or t["genes"] != p["genes"]
            or t["diseases"] != p["diseases"]
            or t.tissues != p.tissues
            or t["populations"]
            or t.subtypes
            or agent70.active(t, t.clinical70)
            or immune69.question_type(t)
        ):
            return
        return explicit

    def run(question, online=False, emit=None, history=(), chart=None):
        if online or chart is not None:
            return old(question, online, emit, history, chart)
        explicit = qualify(question)
        revised = history
        if not explicit and history and sources89.follow(agent, question):
            # The source follow-up engine reruns the seed question. Reapply
            # the same default to that question only, preserving turn indices.
            for i in range(len(history) - 1, max(-1, len(history) - 13), -1):
                turn = history[i]
                raw = turn.get("question", "")
                seed = qualify(raw)
                if seed:
                    revised = list(history)
                    revised[i] = dict(turn, question=seed)
                    break
                if turn.get("reset") or RESET.search(raw) or not sources89.follow(agent, raw):
                    break
        if not explicit:
            return old(question, online, emit, revised, chart)
        label = (
            "默认参照为研究对照。"
            if re.search("[一-鿿]", question)
            else "Study controls (default) · "
        )

        def progress(event):
            if (
                isinstance(event, dict)
                and event.get("phase") == "database"
                and event.get("preview")
            ):
                event = dict(event, preview=label + event["preview"])
            emit(event)

        packet = old(explicit, False, progress if emit else None, history, chart)
        if packet.get("memory", {}).get("intent") != "donor" and not any(
            r.get("representative105") for r in packet.get("records", ())
        ):
            return packet
        return dict(
            packet,
            default_reference107="control",
            result=dict(packet["result"], answer=label + packet["result"]["answer"]),
        )

    agent.run = run
    agent._default107 = True
    return agent
