"""Keep an unrecognized or negated donor comparison from inheriting a stale entity."""

from datetime import datetime, timezone
import re
from context66 import RESET
from direction87 import direction87
from recall88 import recall88
from immune69 import LIMIT_IDENTIFIERS
import free86, scope85, scoped71

rx = free86.rx
NEG = rx(
    r"^(?:请\s*)?(?:不(?:要看|要|是|想看|看|用|考虑|再看|包括)|别看|排除|去掉|剔除|并非|(?:not|exclude|omit|remove|ignore|without|do not (?:use|include|show)|don.t (?:use|show|include))\b)\s*"
)
SUB = rx(
    r"\s*(?:[,;，]|而是|换成|改为|改成|改看|只看|换为|换到|切换到|\binstead (?:use|show)\b)\s*"
)
REFERENCE = rx(
    r"^(?:健康(?:对照组?|参照组?|人|供者|个体)|(?:the )?healthy(?: (?:controls?|donors?))?)(?:了|呢|后)?$"
)
DISEASE = rx(
    r"癌|肿瘤|白血病|综合征|肾炎|肝炎|肺炎|疾病(?:到|为|换成|改成)|新冠|心梗|脑梗|结核|未知(?:疾病|病种)|非典|艾滋病|[一-鿿]{1,8}(?<!疾)病(?=与|和|及|呢|相比|比较|$)|\b(?:cancers?|leuk[ae]+mia|tumou?rs?|carcinoma|sarcoma|lymphoma|glioma|malignan(?:cy|cies)|[a-z]+itis|[a-z]+oma|covid(?:[- ]?19)?|coronavirus|hiv|tuberculosis|syndrome|unknown disease|change (?:the )?disease to)\b"
)
GENE = rx(r"(?:基因(?:符号)?|\bgenes?(?: symbol)?)\s*[:：]?\s*([A-Za-z][a-z0-9_-]{2,32})")
TOKEN = re.compile(r"(?<![a-zA-Z0-9_-])([A-Z][A-Z0-9_-]{2,32})(?![a-zA-Z0-9_-])")
COMPARE = rx(r"与|相比|对照|参照|\b(?:vs\.?|versus|against|compared with|controls?|references?)\b")
CHANGE = rx(
    r"^(?:改|转|换|再看|只看|切换|那|比较|看|what about|how about|switch|show|compare|change|use|now)|呢[?。! ]*$"
)
OTHER = rx(
    r"文献|假说|实验|治疗|用药|疗效|药物|剂量|诊断|机制|蛋白|亚群|空间|程序|拟时序|甲基化|基因集|通路|相关性|富集|\b(?:therap\w*|treatment|trials?|drug|dose|medication|diagnos\w*|hypothes\w*|literature|papers?|pubmed|spatial|protein|pathways?|programs?|mechanism|enrich\w*|correlat\w*|bulk|markers?|subtypes?|microarray|paired|log2fc|survival)\b"
)
CONTROL = rx(
    r"^(?:研究对照|所有对照|全部对照|别的研究对照|其他研究对照|(?:all |other )?study controls?)(?:呢| instead)?$"
)
SKIP = {
    "NORMAL",
    "FDR",
    "FOLD",
    "CI",
    "FACS",
    "GWAS",
    "SNP",
    "IL",
    "HIGH",
    "LOW",
    "RNA",
    "GENE",
    "CASE",
    "CASES",
    "CONTROLS",
    "HEALTHY",
    "CONTROL",
    "LET",
    "DEG",
    "FISH",
    "HE",
    "PCA",
    "FDR",
    "LEVEL",
    "HUMAN",
    "RNA-SEQ",
    "FC",
    "LOG2",
    "PVAL",
    "P-VALUE",
    "P-VALUES",
    "FDR",
    "HLA",
    "DONORS",
    "DATA",
    "ILC",
    "CD8",
    "CD4",
    "TH1",
    "TH2",
    "TH17",
    "MHC",
    "TYPE",
    "ONLY",
    "ALL",
    "SHOW",
    "VS",
    "WITH",
    "SUBSET",
    "CELL",
    "CELLS",
    "ANY",
} | set(LIMIT_IDENTIFIERS)


def prompt(q, history, kind):
    zh = bool(re.search("[一-鿿]", q))
    text = {
        "disease": (
            "未匹配到新病种。请提供平台中的疾病名或缩写。",
            "No match for the new disease. Enter its name or abbreviation from the disease list.",
        ),
        "gene": (
            "未识别要比较的基因。请核对人类基因符号。",
            "I could not match the requested gene. Check the human gene symbol.",
        ),
        "entity": (
            "未识别新的比较对象。请写明疾病名或人类基因符号。",
            "I could not match the new comparison. Enter a disease name or human gene symbol.",
        ),
        "genes": ("要改查哪个基因？", "Which gene should replace the excluded gene?"),
        "diseases": ("要改查哪种疾病？", "Which disease should replace the excluded disease?"),
        "reference": (
            "研究对照中未标明健康的样本，健康状况未知。请选择研究对照或明确标注的健康对照。",
            "An unspecified control is not necessarily unhealthy. Choose study controls or explicitly healthy controls.",
        ),
    }[kind][0 if zh else 1]
    return dict(
        version="HiMOAgent 89",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[], diseases=[], populations=[]),
        records=[],
        trace=[],
        literature=dict(status="off", items=[]),
        result=dict(mode="no_match", answer=text, evidence=[], ids=[], next=""),
        memory=dict(topic="", available=len(history), intent="clarify", reset=True),
    )


def negative(agent, q):
    """Only rewrite an explicit exclusion or a replacement of the same kind."""
    m = NEG.match(q)
    if not m or re.search(
        r"不排除|不要排除|未显著|不显著|not significant|not tested|not elevated|not higher|not lower|not detected|not expressed|not all",
        q,
        re.I,
    ):
        return
    parts = SUB.split(q[m.end() :].rstrip("?。! ."), maxsplit=1)
    x = parts[0].strip()
    y = parts[1].strip() if len(parts) > 1 else ""
    zh = bool(re.search("[一-鿿]", q))
    if REFERENCE.fullmatch(x):
        if y and not CONTROL.fullmatch(y):
            return
        return "", "排除健康对照" if zh else "Exclude healthy controls"
    old = agent.route(x)
    if old["programs"] or old["accessions"] or old["probes"]:
        return
    for k in ("genes", "diseases"):
        if not old[k] or len(old[k]) > 1:
            continue
        if y:
            new = agent.route(y)
            if (
                len(new[k]) == 1
                and not new["accessions"]
                and not new["programs"]
                and not NEG.search(y)
                and new[k] != old[k]
            ):
                head = "" if CHANGE.match(y) else "改看 " if zh else "What about "
                return "", head + y + "?"
        return k, ""


NONHEALTH = rx(r"非健康对照|\bunhealthy controls?")


def unknown(agent, q):
    if NONHEALTH.search(q):
        return "reference"
    if not (DISEASE.search(q) or GENE.search(q) or TOKEN.search(q)):
        return
    p = agent.route(q)
    if (
        p["accessions"]
        or p["programs"]
        or p["probes"]
        or p.subtypes
        or p["design"]
        or p["marker"]
        or p["spatial"]
        or p["methyl"]
    ):
        return
    if not p["diseases"] and DISEASE.search(q):
        return "disease"
    if getattr(p, "unrecognized69", None):
        return "gene"
    if not p["genes"]:
        explicit = GENE.search(q)
        if (
            explicit
            and (any(ch.isdigit() for ch in explicit[1]) or explicit[1].isupper())
            and explicit[1].upper() not in SKIP
        ):
            return "gene"
        if (
            not p["diseases"]
            and not p["populations"]
            and not p.tissues
            and (CHANGE.search(q) or COMPARE.search(q) or TOKEN.fullmatch(q.rstrip(" ?!.")))
        ):
            for tok in TOKEN.findall(q):
                if (
                    tok in SKIP
                    or tok in agent.gset
                    or tok in agent.b.sym
                    or tok in agent.index
                    or tok in {d.upper() for d in agent.dx}
                ):
                    continue
                if any(ch.isdigit() for ch in tok):
                    return "gene"
                if len(tok) >= 3 and COMPARE.search(q):
                    return "entity"


def prior(agent, history, chart, target):
    if chart is not None:
        if not isinstance(chart, dict) or chart.get("kind") != "gene":
            return
        return agent.views71.validate(chart)
    if not history:
        return
    h = history[:target] if target else history
    if not h or h[-1].get("reset"):
        return
    request = "Which projects are these?"
    v = direction87.resolve(agent, request, h) or free86.resolve(agent, request, h)
    if v:
        return v[0]
    return recall88.branch(agent, request, h)


def prefix(target, q):
    if not target:
        return ""
    return "回到第" + str(target) + "轮，" if "第" in q else "Back to turn " + str(target) + ", "


def replay(agent, history):
    # Keep earlier explicit replacements consistent. Do not read answers or scopes.
    updated = None
    for i, row in enumerate(history):
        text = row["question"]
        if (
            row.get("reset")
            or len(text) > 300
            or not (NEG.match(text) or recall88.PREFIX.match(text))
            or OTHER.search(text)
        ):
            continue
        part = recall88.split(text, i + 1)
        if not part:
            continue
        target, q = part
        action = negative(agent, q)
        if action and action[1] and prior(agent, (updated or history)[:i], None, target):
            if updated is None:
                updated = list(history)
            updated[i] = dict(row, question=prefix(target, text) + action[1])
    return updated or history


def install(agent):
    if getattr(agent, "_guard89", False):
        return
    old = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            (history or chart is not None)
            and len(question) <= 300
            and not (
                RESET.search(question)
                or free86.blocked(question)
                or OTHER.search(question)
                or scope85.DANGER.search(question)
                or scoped71.CLINIC.search(question)
            )
        ):
            part = recall88.split(question, 1000 if chart is not None else len(history) + 1)
            if part:
                target, q = part
                if history and chart is None:
                    history = replay(agent, history)
                neg = negative(agent, q)
                mismatch = neg[0] if neg else unknown(agent, q)
                if (mismatch or neg) and prior(agent, history, chart, target):
                    if mismatch:
                        return prompt(q, history, mismatch)
                    question = prefix(target, question) + neg[1]
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._guard89 = True
