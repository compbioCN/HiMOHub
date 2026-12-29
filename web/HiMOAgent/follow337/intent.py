"""Narrow bilingual follow-ups. Raw answers and saved client scopes are never inputs."""

import re
import donors321
import subset307
from research68 import blocked


def rx(s):
    return re.compile(s, re.I | re.ASCII)


def clean(q):
    return " ".join(q.strip().strip(" ?!.,;。？！；，").split()) if isinstance(q, str) else ""


# Only a single, exact matrix symbol and an observation question can introduce
# a cross-gene count. A scope change or an unrecognised qualifier is not dropped.
GENE = rx(r"(?<![a-z0-9._-])[a-z][a-z0-9_-]{1,36}(?![a-z0-9_-])")
COVER = rx(
    r"供者|受试者|患者|病人|人数|多少人|缺测|\b(?:donors?|participants?|people|patients?|subjects?|missing)\b"
)
WORDS = set(
    (
        "switch change focus move over use what about now instead if i we look at show try for on the gene "
        "to and is that these this they are were do did does would will with still from both sites across "
        "same different all any how many more fewer there missing observed actually measured tested values "
        "number of new compare donor donors codes unique distinct samples participants participant subjects "
        "subject patients patient people have measurements data expressions results contribute contributed "
        "included available overlap as before earlier previous study analysis in too either also remain count "
        "counts changed contributors difference exactly which expressed covered has a coverage using only"
    ).split()
)
CHINESE = rx(
    r"再看|请看|切换到|换[成为到]?|改[成为看]?|如果|那么|现在|一个基因|这个基因|基因|还是|是否|相同|一样|不同|同样|同一|之前|原先|前面|上次|相比|比|和|与|都|有|测到|测得|测量值|测量|缺测|表达|效|值|的|供者|受试者|患者|病人|编码|人数|参与|分析|多少|有没有|变化|变|几个|人|哪些|位|名|批|组|共用|共有|重合|重叠|个|实际|来自|两处|两部位|在|了|吗|呢|还|也|是|只|看"
)
PUNCT = re.compile(r"[\s,.。，?!！？:：;；、]+")
TIME = rx(
    r"治疗前后|用药前后|纵向|\b(?:pre[ -]?post|before and after|longitudinal|pre[- ]?treatment and post[- ]?treatment)\b"
)
TIME_WORDS = set(
    (
        "can i we treat this these those it as are they paired pairs pairing observations samples biopsies "
        "measurements changes donors values comparisons groups the data analysis use a do is and or "
        "before after therapy treatment longitudinal pre post time points compare from patient participants "
        "patients within same over time perform make considered actual really pretreatment posttreatment"
    ).split()
)
TIME_CN = rx(
    r"可以|能否|能不能|能|这是|这些|这|数据|样本|病例|供者|患者|两个组|两组|治疗前后|用药前后|纵向|比较|结果|看作|算作|作为|当作|配对|检验|证据|分析|变化|后|做|是|吗|呢|的"
)
SHARED = rx(
    r"\bbatches (?:shared by|common to|present in|represented in|seen in|with (?:samples|measurements|biopsies) from|containing (?:samples|measurements|biopsies) from) both (?:groups|arms)\b|\bbatches (?:that )?both (?:groups|arms) (?:have in common|share)\b|\b(?:common|shared|overlapping) batches\b|(?:两组|双方|病例(?:组)?[与和及、]对照(?:组)?)(?:中)?(?:都|均|共同)?(?:出现|有|包含|具备|检测到|覆盖|共有)(?:样本|活检|测量值|测量|数据)?(?:的)?(?:检测)?批次|(?:共同|共有|重叠|共享|共用)批次"
)
ONLY = rx(r"只(?:看|保留|用|选)|仅(?:看|用|保留|限)|\bonly\b")
SENSITIVITY = rx(
    r"仍然|还(?:能|成立|显著|支持|有)|支持|稳健|成立|变化|改变|一致|结论|前后|对比|\b(?:still|remain|hold|holds|supported|support|robust|sensitive|change|changed|compare|both results)\b"
)
BATCH_EN = set(
    (
        "please restrict restricting restricted the to analysis if i we use using only just retain include keep "
        "limit limited for is are would does do this that it a result finding effect association both results "
        "remain remains hold holds supported support still robust sensitive change changed how much and "
        "after when what about significant direction same in compare with all batches then shown there any "
        "will conclusions conclusion estimates evidence look at restricted restricting those can select"
    ).split()
)
BATCH_CN = rx(
    r"请|只|仅|限于|限制在|限定在|限制|限定|保留|先|用|若|如果|看看|分析|选择|看|改用|换成|之后|以后|时|后|前|这个|这|的|结果|原来|之前|方向|结论|效应|统计|还|是否|仍然|依然|一样|一致|显著|成立|稳健|支持|变化|改变|差别|有|无|能|那|会|吗|呢|如何|什么|对比"
)
REUSE = rx(
    r"复用|共用|重用|重复|相同|同一批|独立(?:复现|验证|重复|队列)|\b(?:reused?|reusing|overlap|same controls?|shared controls?|independent replication[s]?|independent (?:confirmation|validation|cohorts?))\b"
)
REUSE_EN = set(
    (
        "how many of these those there are two the controls control measurements were reused reused shared "
        "reuse reusing both they can we do these use same all count as an independent a replication "
        "replications validation confirmation from cohorts overlapping overlap did analyses comparisons "
        "cases patients participants donors is this that it samples people groups between actually "
        "results represent biopsies group and or identical common separate really considered repeated"
    ).split()
)
REUSE_CN = rx(
    r"两次|这两次|两项|两种|这两个|这|结果|分析|研究|比较|复用|共用|重用|重复|相同|同一批|是否|可以|还是|能否|能不能|共有|多少|份|个|位|对照组|对照|测量|健康|样本|人|独立|验证|复现|算作|算|认为|视为|是|有|了|的|吗|呢|数据|供者|患者|来自|算不算"
)


def known(text, words, chinese):
    tokens = PUNCT.sub(" ", chinese.sub(" ", text)).strip().lower().split()
    return all(w in words for w in tokens)


def eligible(text):
    return (
        text
        and len(text) <= 192
        and not subset307.RESET(text)
        and not subset307.ACCESSION.search(text)
        and not blocked(text)
    )


def switch(text):
    if not COVER.search(text) or not eligible(text):
        return
    matches = [m for m in GENE.finditer(text) if m[0].lower() not in WORDS]
    if len(matches) != 1:
        return
    (hit,) = matches
    symbol = donors321.route.symbols().get(hit[0].upper())
    if not symbol or not known(text[: hit.start()] + " " + text[hit.end() :], WORDS, CHINESE):
        return
    return symbol


def design(text):
    return (
        TIME.search(text) and eligible(text) and known(text.replace("-", " "), TIME_WORDS, TIME_CN)
    )


def batches(text):
    if not eligible(text):
        return
    if REUSE.search(text) and known(text, REUSE_EN, REUSE_CN):
        return "reuse"
    hits = list(SHARED.finditer(text))
    if len(hits) != 1 or not known(SHARED.sub(" ", text), BATCH_EN, BATCH_CN):
        return
    return "both" if SENSITIVITY.search(text) and not ONLY.search(text) else "shared"
