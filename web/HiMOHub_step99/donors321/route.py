"""Resolve only the GSE20881 response axis. Avoid attributing treatment time to the sites."""

import re, math
from functools import lru_cache
from typing import NamedTuple
import effects286, focus303, samples311, subset307
from .index import lookup, PROJECT, FIELDS, STAT, SITES, KEY

BUTTON = ("Compare all sites, colon and ileum", "并排查看全范围、结肠和回肠")


def rx(s):
    return re.compile(s, re.I | re.ASCII)


BLOCK = rx(
    r"肿瘤|感染|临床建议|推荐|预测|治疗方案|建议|疗效预测|因果|皮肤|空间|蛋白|甲基|单细胞|细胞|亚群|通路|探针|程序|剂量|治疗建议|用药|药物|治疗设计|安慰剂|发炎|未受累|血液|健康|对照组|去掉|排除|例外|机制|性别|年龄|升结肠|降结肠|乙状|直肠|活跃|\b(?:UC|RA|OA|safety|safely|cure|prescribe|treatments|dosage|outcomes?|tumor|cancer|infection|predict|prediction|predictors?|prognosis|whole blood|blood|skin|healthy|controls?|biologic|dose|design|drug|recommend|treatment options|single.cell|cells?|subtype|protein|methylation|spatial|program|correlation|steroid|drug|dose|treatment strategy|causal|remission duration|exclude|un?inflamed|inflamed|sex|age|markers?|sigmoid|ascending|descending|rectum|probes?)\b"
)
RESPONSE = rx(
    r"应答|响应|治疗失败|缓解|\b(?:(?:non[- _]?)?respon(?:se|ders?|ding)|remission|treatment failure)\b"
)
LEFT = rx(
    r"未应答|不应答|无应答|非应答|不响应|未响应|治疗失败|non[- _]?responders?|treatment failure"
)
REG = rx(r"结肠|\bcolon(?:ic)?\b")
ILE = rx(r"回肠|\bile(?:um|al)\b")
POOL = rx(
    r"全范围|总体|合并|全部位|全队列|全肠段|\b(?:overall|pooled|all sites|full (?:study|comparison|cohort)|entire (?:study|cohort))\b"
)
CROSS = rx(
    r"跨肠段|各肠段|两(?:个)?(?:部位|肠段)|并排|并列|三(?:个|项|组|种)(?:结果|范围|比较|一起|都看)|三个都看|\b(?:both sites|across (?:biopsy )?sites|all three|side.by.side|site comparisons?)\b"
)
OVERLAP = rx(
    r"重叠|通用|复用|去重|重复|相同|同一|重合|共同|独立|交集|人数|多少(?:人|位|名|供者)|多少个供者|几名供者|供者数|配对|治疗前后|前后对比|纵向|取材|缺测|\b(?:overlap(?:ping|ped)?|reused?|shared?|same|unique|independent|replication|distinct|pair(?:ed|ing)?|longitudinal|before and after|pre.post|how many (?:donors?|patients?|subjects?|people)|donor counts?|sample size|missing)\b"
)
WHY = rx(
    r"方向|显著|效应|区间|置信|[PQ]值|哪.?组.*高|是什么意思|怎么理解|定义|如何解释|如何解读|含义|标准治疗|\b(?:estimates?|confidence intervals?|significant|effects?|direction|higher|how (?:do i|to) interpret|what does .*mean|[pq] values?)\b"
)
FLIP = rx(r"调换|对调|反向|反过来|颠倒|交换|\b(?:swap|flip|reverse)\b")
RESET = rx(r"解释这个结果|解读这张图|^explain (?:this |the )?(?:view|gene|plot|result)")
TOKENS = rx(r"(?<![a-z0-9_.-])[a-z][a-z0-9_.-]{0,38}(?![a-z0-9_-])")
RESERVED = set(
    (
        "A I AS ALL AND OR BY THE OF IF AT HAVE TEST AGE CELL SINGLE IS FOR IN SHOW RESPONSE CHANGE CASE SITE P Q RNA FDR CI BH ACROSS ANY DOES ARE HAS WAS LEFT WHERE BOTH THEY SAME DO TO CD WE GROUP YES NO GO CAN HOW MANY OVERALL EACH WITH AN IT BE HERE VS THAT THESE THIS DONOR ALL CONTROL DONORS POOL WHEN MY ON ME ABOUT UP WHICH ONLY INSTEAD ASK COLON DID TESTED PATIENTS SPOT BETWEEN FROM TO SEE COUNTS MEAN COMPARE MODELS RAW NUMBER CALL JUST ALL STATUS LIKE LEVEL TWO READ INDEPENDENT REMISSION TOTAL NI CD MR"
    ).split()
)


class Selection(NamedTuple):
    gene: str
    reverse: bool = False
    sites: tuple = SITES


@lru_cache(maxsize=1)
def symbols():
    d = next(v for v in effects286._index()["studies"] if v["key"] == KEY)
    return {s.upper(): s for s in d["symbols"]}


def parse(q):
    if not isinstance(q, str) or not 0 < len(q) <= 192 or subset307.RESET(q) or BLOCK.search(q):
        return
    x = q.strip(" .。?!？！,，")
    if not x or RESET.search(x):
        return
    if re.search(r"[<≥≤=>＜＞]", x):
        return
    from research68 import blocked

    if blocked(q):
        return
    ids = [s.upper() for s in subset307.ACCESSION.findall(x)]
    if ids and set(ids) != {PROJECT}:
        return
    remaining = subset307.ACCESSION.sub(" ", x)
    op = {}
    if ids:
        op["project"] = True
    if RESPONSE.search(remaining):
        op["response"] = True
        if (r := RESPONSE.search(remaining)) and LEFT.match(remaining, r.start()):
            op["reverse"] = True
        if re.search(r"(?:未|无|非|不)(?:应答|响应)|治疗失败", remaining):
            op["reverse"] = not bool(
                re.search(
                    r"(?<![未无非不])(?:应答|响应)|缓解",
                    remaining[: LEFT.search(remaining).start()],
                )
            )
        elif re.search(
            r"non[- _]?responders?|treatment failure", remaining, re.I
        ) and not LEFT.match(remaining, r.start()):
            op["reverse"] = False
    sites = tuple(k for k, pat in zip(SITES, [POOL, REG, ILE]) if pat.search(remaining))
    if CROSS.search(x):
        sites = SITES
    if sites:
        op["sites"] = sites
    if OVERLAP.search(x):
        op["overlap"] = True
    if FLIP.search(x):
        op["flip"] = True
    if WHY.search(x):
        op["stats"] = True
    hits = []
    for w in TOKENS.findall(RESPONSE.sub(" ", remaining)):
        w = w.strip(".")
        if w.upper() in RESERVED or not w:
            continue
        gene = symbols().get(w.upper())
        if gene or re.fullmatch("[A-Z][A-Z0-9_-]{1,37}", w) and any(k.isdigit() for k in w):
            hits.append(gene or w)
    if len(set(hits)) > 1:
        return
    if hits:
        if not ids and not sites and not op.get("response") and not subset307.GENE.fullmatch(x):
            return
        op["gene"] = hits[0]
    if not op:
        return
    return op


def source(reg, chart):
    if (
        not isinstance(chart, dict)
        or chart.get("kind") != "comparison"
        or not chart.get("feature74")
    ):
        return
    token = chart.get("token")
    if not isinstance(token, str) or not re.fullmatch("[0-9a-f]{32}", token):
        return
    item = reg.get(token)
    if not item or item.key[0] != "matrix":
        return
    m = item.meta
    if (
        not m
        or m.get("project", "").split("/")[-1] != PROJECT
        or m.get("feature") != "gene"
        or m.get("group_field") not in FIELDS
        or m.get("paired")
        or m.get("unit") != "donors"
        or {m["group1"], m["group2"]} != {"responder", "non_responder"}
    ):
        return
    raw = chart.get("feature74")
    if not isinstance(raw, str) or not focus303.EXACT.fullmatch(raw):
        return
    g = symbols().get(raw.upper())
    if not g:
        return
    return Selection(g, m["group1"] == "non_responder", (SITES[FIELDS.index(m["group_field"])],))


def valid(d, state):
    if not d or not d.get("focus303") or len(d.get("records", ())) != 1:
        return False
    v = d["records"][0]["stats"]
    z = lookup(state.gene, state.reverse)["rows"][SITES.index(state.sites[0])]
    return (
        z["effect_status"] == "tested"
        and v["group1"] == z["group1"]
        and v["group2"] == z["group2"]
        and v["group_n1"] == z["design_n1"]
        and v["group_n2"] == z["design_n2"]
        and v["global_tests"] == z["bh_tests"]
        and all(
            v.get(k) is not None and math.isclose(v[k], z[k], abs_tol=1e-13, rel_tol=1e-13)
            for k in STAT
        )
    )


def begin(op):
    return op.get("project") and op.get("gene") and op.get("response")


def change(s, op):
    rev = op.get("reverse", s.reverse)
    if op.get("flip"):
        rev = not rev
    return Selection(
        op.get("gene", s.gene), rev, op.get("sites", SITES if op.get("overlap") else s.sites)
    )


def state(q, h, anchor):
    op = parse(q)
    if not op:
        return
    if begin(op):
        return change(Selection(op["gene"]), op)
    if op.get("project") and not op.get("response"):
        return
    s = anchor
    active = False
    for turn in h[-24:]:
        prior = turn.get("question", "")
        if turn.get("reset") or RESET.search(prior):
            s = anchor
            active = False
        prev = parse(prior)
        if not prev:
            s = anchor
            active = False
            continue
        if begin(prev):
            s = change(Selection(prev["gene"]), prev)
            active = True
        elif s and (
            active
            or prev.get("sites")
            or prev.get("overlap")
            and not samples311.ASK.fullmatch(prior.strip())
        ):
            s = change(s, prev)
            active = True
    if not s:
        return
    if not active and anchor:
        if not op.get("sites") and not op.get("overlap"):
            return
        if samples311.ASK.fullmatch(q.strip()):
            return
    return change(s, op)
