"""Exact editable questions from a selected study row, including symbols colliding with words."""

from functools import wraps
from pathlib import Path
import json, re
from workflows356 import replace
import expand357

D = Path(__file__).resolve().parent
GENE = r"([A-Z0-9][A-Z0-9_.-]{0,59})"
PATTERNS = [
    re.compile(t.replace("@", GENE))
    for t in [
        r"Compare @ across COPD lung donor studies\.",
        r"比较 @ 在慢阻肺肺组织各项供者研究中的差异。",
        r"What is the donor estimate for @ in (GSE\d+)\?",
        r"请核对 @ 在 (GSE\d+) 的供者模型结果。",
    ]
]


def install(a):
    from donors358 import scope
    from research68 import blocked

    prev = scope.parse
    if getattr(prev, "templates359", False):
        return

    @wraps(prev)
    def parse(q, prior=None, origin=0):
        if isinstance(q, str) and len(q) < 180:
            t = scope.RESET.sub("", q)
            for pat in PATTERNS:
                m = pat.fullmatch(t)
                if not m:
                    continue
                g = m[1]
                if blocked(q) or g not in scope._genes():
                    return
                if pat.groups == 1:
                    return scope.Scope("COPD", "Lung", g)
                if m[2] in scope.REGISTER:
                    return scope.Scope(*scope.REGISTER[m[2]], g, project=m[2])
                return
        return prev(q, prior, origin)

    parse.templates359 = True
    scope.parse = parse


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import handoff359\nhandoff359.install(assistant65)\n" + at)


def build(out):
    js = (D.parents[1] / "HiMOHub_step357/public/agent37.js").read_text()
    js = replace(js, "reset=kind==='rna'&&", "reset=['rna','lung','estimate'].includes(kind)&&")
    models = {
        str(p["id"]) + "|" + p["key"]: ("COPD" if p["disease"] == "COPD" else p["project"])
        for p in expand357._models()
    }
    at = "   const question=scopes356.donor(id,model,flip,gene,zh)"
    js = replace(
        js, at, replace((D / "entry.js").read_text(), "__MODELS359__", json.dumps(models)) + at
    )
    (out / "agent37.js").write_text(js)
