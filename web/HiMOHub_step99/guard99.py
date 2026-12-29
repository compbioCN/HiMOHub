"""Stop unsupported disease-specific queries from silently using the entire atlas.

The spelling hint is only a proposal. No statistics are run under a suggested
diagnosis until the user selects it. Only catalogue titles may be suggested.
"""

import difflib, re, unicodedata
from guard89 import guard89
import free86, scope85, scoped71

# Check disease evidence before atlas-wide fallbacks in the local assistant.
clinical = re.compile(
    r"白血病|恶性肿瘤|癌|肉瘤|淋巴瘤|骨髓瘤|胶质瘤|综合征|综合症|关节炎|脊柱炎|肠炎|肾炎|肝炎|血管炎|肺炎|结核|新冠|白癜风|红斑狼疮|皮炎|肠道疾病|糖尿病|冠心病|肾病|罕见病|未收录疾病|\b(?:[a-z]+(?:itis|carcinoma|sarcoma)|glioma|myeloma|melanoma|lymphoma|NSCLC|SCLC|PDAC|AML|GBM|HCC|cancers?|tumou?rs?|carcinoma|leuk[ae]+mia|malignanc(?:y|ies)|tuberculosis|syndrome|diabetes|COVID(?:[ -]?19)?|HIV)\b",
    re.I,
)
request = re.compile(
    r"哪些细胞|升高|降低|上调|下调|对照|表达|比较|检出|差异|病种|供者|\b(?:express\w*|higher|lower|elevated|differential|compared|controls?|versus|increase\w*|decrease\w*|vs|donors?|detected|abundan\w*|high|low)\b",
    re.I,
)
position = re.compile(
    r"\b(?:in|with|among|for|about|from)\s+(?:(?:people|patients|individuals|donors) (?:with|having) )?([a-z][a-z'’ -]{3,60}?)(?=\s+(?:in|compared|against|vs|versus|relative to|cases?|patients?|donors?|samples?|tissues?|cells?|and|or|compared|show|express\w*|have|are)\b|[?.!,;]|$)",
    re.I,
)
cnposition = re.compile(
    r"(?:在|换成|比较|患有|^)([一-鿿]{3,19}?)(?=中|患者|与健康|相较|中的|和对照|呢|的样本)"
)
generic = re.compile(
    r"^(?:(?:all |other |human |chronic |autoimmune |inflammatory |different |these |which )*(?:diseases?|conditions?|inflammation|cancer genes?|cases?|studies|datasets?|tissues?|the atlas)|(?:healthy|normal|blood|skin|t cells?|b cells?|immune cells?|lung|colon|liver|control|the database|general))$",
    re.I,
)


def clean(term):
    return "".join(c for c in unicodedata.normalize("NFKD", term).casefold() if c.isalnum())


def titles(a):
    return [
        (clean(d[col]), d[col])
        for d in a.dx.values()
        if d.get("entries")
        for col in ("label", "disease")
        if len(clean(d[col])) >= 3
    ]


def similar(name, title_list):
    needle = clean(name)
    cn = bool(re.search("[一-鿿]", name))
    if len(needle) < (4 if cn else 6):
        return
    candidates = []
    for token, label in title_list:
        if (
            abs(len(token) - len(needle)) > max(2, len(needle) // 6)
            or token.isascii() != needle.isascii()
        ):
            continue
        score = difflib.SequenceMatcher(None, token, needle).ratio()
        if score >= (0.79 if cn else 0.84) and score < 1:
            candidates.append((score, label))
    candidates.sort(reverse=True)
    if candidates and (len(candidates) == 1 or candidates[0][0] - candidates[1][0] > 0.055):
        return candidates[0][1]


def check(a, question, history, known):
    if len(question) > 320 or not request.search(question):
        return
    if (
        free86.blocked(question)
        or scope85.DANGER.search(question)
        or scoped71.CLINIC.search(question)
    ):
        return
    q = free86.normalize(question)
    hints = [*position.finditer(q), *cnposition.finditer(q)]
    if not (hints or clinical.search(q)):
        return
    p = a.route(q)
    if (
        p["diseases"]
        or p["accessions"]
        or p["probes"]
        or p["programs"]
        or not p["genes"]
        or p["design"]
    ):
        return
    if p["spatial"] or p["methyl"]:
        return
    for m in hints:
        term = m[1].strip()
        if generic.fullmatch(term) or not term:
            continue
        alt = similar(term, known)
        if alt:
            # Show only a clean proposed atlas query, never a command or unrelated text.
            fixed = q[: m.start(1)] + alt + q[m.end(1) :]
            corrected = a.route(fixed)
            if len(corrected["diseases"]) != 1 or corrected["genes"] != p["genes"]:
                continue
            d = guard89.prompt(q, history, "disease")
            d["result"]["answer"] = (
                f"未匹配到“{term}”。是否要查{alt}？"
                if p["zh"]
                else f"No disease match for “{term}”. Did you mean {alt}?"
            )
            d["result"]["follow"] = fixed
            return d
    if not clinical.search(q):
        return
    d = guard89.prompt(q, history, "disease")
    d["result"]["answer"] = (
        "未匹配到该疾病。请使用疾病目录中的名称或缩写。"
        if p["zh"]
        else "No matching disease in this atlas. Use a name or abbreviation from the disease list."
    )
    return d


def install(agent):
    if getattr(agent, "_scope99", False):
        return
    old = agent.run
    known = titles(agent)

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            guard = check(agent, question, history, known)
            if guard:
                return guard
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._scope99 = True
