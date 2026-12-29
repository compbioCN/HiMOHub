"""Resolve only public donor codes scoped by a study or a verified spatial record."""

from dataclasses import dataclass
import re
from ask403 import scope as base
from spacepair394.schema import registry

pat = base.pattern
DONOR = pat(r"(?<![a-z0-9])D\d{3}(?![a-z0-9])")
SAME = pat(
    r"同人|同一(?:个|名|位)?(?:供者|患者|病人|人|个体|受试者)|(?:他|她|这名供者|该供者|这个人|这位|这人)(?:的)?(?:所有|其余|全部|其他|另一|记录|切片|供者|患者)|(?:same|this|that) (?:donor|individual|patient|person|subject|participant)|other (?:sections?|slices?|records?)|paired records"
)
CHANGE = pat(
    r"这一对|这两张|这两条|this pair|these (?:two )?(?:records|sections)|选片|换片|选择记录|不同切片|各取|重复记录|范围|极值|最高|最低|最小|最大|变化方向|反转|变号|翻转|取值|下限|上限|两侧|每侧|组合|全部记录|所有记录|所有切片|换成|改成|record[ -]choice|single[ -]record|pick|record[s]? per side|repeat(?:ed)? (?:record|section)|rang[e]|choice|choose|minimum|maximum|lowest|highest|reverse|flip|direction|combinations?|all (?:sections?|slices?|records?)|one per side|switch (?:genes|to)|replace|instead|改用"
)
INVALID = pat(
    r"单细胞|中性粒|治疗效果|预后|通路|显著性|空间蛋白|置信区间|机制|用药|批次|分解|再加|分型|细胞群|配体|去掉|剔除|去除|汇总所有人|其他人|其他患者|其他供者|跨项目合并|统计检验|single[ -]cell|confidence|significan|p[ -]?value|treatment response|other donor|across donors|pool(ed)?|omit|exclude"
)
NEW = pat(
    r"^(?:重新开始|换个问题|另一个问题|start over|ignore previous|forget previous|new conversation)"
)
AD = pat(r"(?<![a-z])AD(?![a-z])")
SCOPE = pat(
    r"(?<![a-z])(?:study|project|cohort|dataset|case|donor)s?(?![a-z])|研究|项目|队列|患者|供者|受试者"
)


@dataclass(frozen=True)
class Donor:
    genes: tuple
    project: str
    code: str
    dx: str = ""
    ids: tuple = ()
    issue: str = ""
    origin: int = 0
    choices: bool = False
    selected: tuple = ()


def step(text, last, i, history=False):
    if not isinstance(text, str) or not text or len(text) > 360:
        return
    if base.RESET.match(text) or NEW.match(text):
        last = None
        text = base.RESET.sub("", text)
    codes = DONOR.findall(text)
    same = SAME.search(text)
    own = isinstance(last, Donor)
    pending = own and last.issue
    cited = base.ID.findall(text)
    change = CHANGE.search(text)
    # Changing the gene pair on a specific spot keeps that record in scope.
    if not own and not codes and not same and len(cited) < 2:
        change = CHANGE.search(
            re.sub(r"换成|改成|改用|switch (?:genes|to)|replace|instead", " ", text, flags=re.I)
        )
    if not (codes or same or own or (change and last and last.sid)):
        return base.match(text, last, i, history) if history else None
    if base.INVALID.search(text) or INVALID.search(text) or base.MULTI.search(text):
        return
    from research68 import blocked

    if blocked(text):
        return
    if not last and not (base.JOINT.search(text) or base.SPACE.search(text) or change or cited):
        return
    studies, links, _ = registry()
    keys, records, markers = base.dictionary()
    codes = {k.upper() for k in codes}
    tokens = [k.upper() for k in cited]
    projs = set()
    recs = []
    for k in tokens:
        if k in records:
            sid = records[k]
            projs.add(links[sid])
            recs.append(sid)
        elif k in keys:
            projs.add(keys[k])
        elif k == keys["HCA"].upper():
            projs.add(keys["HCA"])
        else:
            return
    dx = [name for name, v in base.NAMES.items() if re.search(v[2], text, re.I)]
    sites = [k for k, v in base.SITES.items() if re.search(v, text, re.I)]
    raw = base.ID.sub(" ", DONOR.sub(" ", text))
    genes = []
    for term in base.TERM.findall(base.ROW.sub(" ", raw)):
        word = term.strip("-.")
        key = word.upper()
        if key in base.STOP:
            continue
        if key in markers and (word.isupper() or len(key) > 3 or any(c.isdigit() for c in key)):
            if key not in genes:
                genes.append(key)
        elif any(c.isdigit() for c in key) or word.isupper() and len(word) > 1:
            return
    if not genes and last:
        genes = list(last.genes)
    if len(genes) != 2:
        return
    origin = i if last else 0

    def issue(why):
        return Donor(tuple(genes), project, code, name, issue=why, origin=origin)

    if own:
        known = last.project
        prior = last.dx
        prior_code = last.code
        if pending in ("multiple", "different"):
            prior_code = prior = ""
    elif last and not last.issue:
        p = {k for k, n in last.targets}
        known = next(iter(p)) if len(p) == 1 else ""
        n = {n for k, n in last.targets if n}
        prior = next(iter(n)) if len(n) == 1 else ""
        prior_code = studies[known]["records"][last.sid]["donor"] if known and last.sid else ""
    else:
        known = prior = prior_code = ""
    project = next(iter(projs)) if len(projs) == 1 else known
    name = (
        next(iter(dx))
        if len(dx) == 1
        else prior
        if pending or (not projs and not codes) or not own and not projs
        else ""
    )
    code = next(iter(codes)) if len(codes) == 1 else prior_code
    if len(codes) > 1 or len(projs) > 1 or len(dx) > 1 or len(sites) > 1:
        project = code = name = ""
        return issue("multiple")
    if recs and not codes:
        inferred = {studies[project]["records"][k]["donor"] for k in recs}
        if len(inferred) > 1:
            return issue("multiple")
        found = next(iter(inferred))
        if same and prior_code and (found != prior_code or known != project):
            return issue("different")
        if not (own and not same and len(recs) == 1 and not change):
            code = found
    if (
        own
        and not codes
        and not recs
        and not pending
        and (
            base.OTHER.search(text)
            or base.BOTH.search(text)
            or (projs and known and known != project)
        )
    ):
        project = ""
        return issue("different")
    if (
        not codes
        and not recs
        and not same
        and not change
        and not (pending and (projs or dx))
        and not (own and (base.JOINT.search(text) or base.ROW.search(text)))
    ):
        return
    if not code:
        if same or pending:
            return issue("code")
        return
    if AD.search(text):
        return issue("ad")
    if not project:
        return issue("study")
    if base.BLOCK.search(text):
        return issue("block")
    if same and known and (known != project or prior_code and code != prior_code):
        return issue("different")
    if known and known != project and not codes and not pending:
        return issue("different")
    study = studies[project]
    if sites and sites != [study["site"]]:
        return issue("scope")
    ids = tuple(sorted(k for k, u in study["records"].items() if u["donor"] == code))
    if not ids:
        return issue("missing")
    if set(recs) - set(ids):
        return issue("different")
    groups = {study["assignments"].get(k, (None, None))[0] for k in ids}
    if len(groups) != 1:
        return issue("scope")
    group = next(iter(groups))
    if name and group != name:
        return issue("scope")
    if (
        base.HEALTH.search(text)
        and study["paired"]
        and not all(study["records"][k]["condition"] == "Healthy" for k in ids)
    ):
        return issue("scope")
    if own and recs and len(recs) == 1 and not codes and not same and not change:
        # Explicit record handoff. The S403 resolver keeps the local spot row.
        old = base.Request(tuple(genes), ((project, group),))
        return base.match(text, old, i, history)
    if not recs and base.ROW.search(text):
        return issue("row")
    selected = ()
    if len(recs) > 1:
        if len(recs) != 2 or not study["paired"] or not group:
            return issue("sides")
        sides = {study["assignments"][k][1]: k for k in recs}
        if set(sides) != {"case", "ref"}:
            return issue("sides")
        selected = (sides["case"], sides["ref"])
    return Donor(tuple(genes), project, code, group or "", ids, "", origin, bool(change), selected)


def resolve(q, h):
    if not isinstance(q, str) or len(q) > 360 or not isinstance(h, (list, tuple)):
        return
    h = h[-24:]
    if not (
        DONOR.search(q)
        or SAME.search(q)
        or CHANGE.search(q)
        or any(
            isinstance(x, dict)
            and isinstance(x.get("question"), str)
            and len(x["question"]) <= 360
            and (DONOR.search(x["question"]) or SAME.search(x["question"]))
            for x in h
        )
    ):
        return
    prev = None
    tracked = False
    for i, r in enumerate(h):
        prev = (
            step(r.get("question"), None if r.get("reset") else prev, i, True)
            if isinstance(r, dict)
            else None
        )
        if isinstance(prev, Donor):
            tracked = True
        elif not prev:
            tracked = False
    result = step(q, prev, len(h))
    if (
        tracked
        and isinstance(prev, base.Request)
        and prev.sid
        and not result
        and base.ROW.search(q)
        and not DONOR.search(q)
    ):
        return base.match(q, prev, len(h))
    if isinstance(result, Donor) or isinstance(prev, Donor) and isinstance(result, base.Request):
        return result
