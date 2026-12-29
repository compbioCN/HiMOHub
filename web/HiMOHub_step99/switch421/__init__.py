"""A research follow-up must exactly match the selected study's native gene list."""

import re
from functools import wraps
import long396

SELECT = re.compile(
    r"\s*(?:换成|改成|换为|改为|基因[：:=]|GENE\s*[:=]|SWITCH TO\s+|WHAT ABOUT\s+)\s*([A-Za-z0-9][A-Za-z0-9_.-]{0,62})\s*(?:呢)?\s*[?？。]?\s*",
    re.I | re.ASCII,
)


def install(mod):
    old = mod.step
    if getattr(old, "_switch421", False):
        return

    @wraps(old)
    def step(q, prev=None):
        if prev and isinstance(q, str) and len(q) <= 100:
            m = SELECT.fullmatch(q)
            if m:
                name = m[1].upper()
                if name in (
                    "BASELINE",
                    "PBO",
                    "UST",
                    "COMPLETE",
                    "ALL",
                    "PLACEBO",
                    "RESPONSE",
                    "TIME",
                    "DATA",
                    "CD",
                    "ENDPOINT",
                    "DONORS",
                ) and not re.match(r"\s*(?:GENE\s*[:=]|基因[：:=])", q, re.I):
                    return old(q, prev)
                ns, index, _ = long396._matrix(mod.KEY)
                if name in index:
                    return ns[index[name]], prev[1], prev[2]
                if re.match(r"\s*(?:GENE\s*[:=]|基因[：:=])", q, re.I):
                    return "", prev[1], prev[2]
        if prev and not prev[0]:
            return old(q, None)
        return old(q, prev)

    answer = mod.answer

    def reply(a, q, h, s, emit):
        if s[0]:
            return answer(a, q, h, s, emit)
        import molecule292

        zh = bool(re.search("[一-龥]", q))
        meta = dict(
            genes=[],
            diseases=["CD"],
            sites=["ileum"],
            accessions=["GSE112366"],
            zh=zh,
            origin=len(h),
        )
        text = (
            "GSE112366 中没有完全匹配的基因符号。请用基因原名重试。"
            if zh
            else "No exact gene symbol in GSE112366. Retry with a symbol from this matrix."
        )
        return molecule292.answer(a, q, h, meta, "paired median change", 421, False, emit, text, [])

    mod.answer = reply
    step._switch421 = True
    mod.step = step


def server_patch(src, once):
    tag = "import ask420\nask420.install(assistant65)"
    return once(
        src, tag, "import ask420,switch421\nswitch421.install(ask420)\nask420.install(assistant65)"
    )


def build(out):
    from pathlib import Path
    from workflows356 import replace

    src = (Path(__file__).resolve().parents[2] / "HiMOHub_step418/public/agent65.js").read_text()
    tag = "     if(data.donor409&&data.records?.length){"
    return (out / "agent65.js").write_text(
        replace(src, tag, (Path(__file__).parent / "gene.js").read_text() + "\n" + tag)
    )
