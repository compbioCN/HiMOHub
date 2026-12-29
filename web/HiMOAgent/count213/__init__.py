"""Study-local count questions. Use the public current catalogue and the fitted all-population models."""

from functools import wraps
import re
from urllib.parse import urlencode
from dataclasses import dataclass


def rx(s):
    return re.compile(s, re.I)


_ACCESSION = rx(
    r"(?<![A-Za-z0-9_-])(?:(?:GEO|ArrayExpress|CELLxGENE|HCA|DDBJ GEA|OMIX)/)?(GSE\d{3,9}|E-(?:MTAB|GEAD)-\d+|OMIX\d+|[a-f0-9]{8}-(?:[a-f0-9]{4}-){3}[a-f0-9]{12})(?![A-Za-z0-9_-])"
)
_COUNT = rx(
    r"多少|几|数量|人数|总数|样本量|数目|(?:样本|供者|供体|表达谱|细胞|细胞核|人)数|\b(?:how many|count[s]?|number|size|total)\b"
)
_DONOR = rx(
    r"供者|供体|人数|几人|多少(?:名|位|个)?人|受试者|参与者|\b(?:donor|subject|participant|person|people)s?\b"
)
_SAMPLE = rx(r"样本|样品|\b(?:samples?|GSMs?)\b")
_PROFILE = rx(r"表达谱|细胞|单核|\b(?:profiles?|cells?|nuclei|nucleus)\b")
_MODEL = rx(
    r"差异表达|差异分析|差异模型|表达模型|差异检验|差异比较|供者模型|\b(?:DE|DEG|differential expression|differential analysis|expression models?)\b"
)
_ORIGINAL = rx(r"原始|原来|最初|更新前|原图谱|\b(?:original|initial|previous|before linkage)\b")
_LINK = rx(r"关联|对应|覆盖|链接|\b(?:linked|linkage|associated|coverage|covered)\b")
# The small vocabulary is deliberate. Unknown selectors, genes, therapies, arm
# comparisons, explicit pairing, designs and subject-level lookups fall through.
_CN = rx(
    r"单细胞|单核|细胞核|细胞|表达谱|差异表达模型|差异分析模型|差异表达|差异分析|差异模型|表达模型|差异检验|差异比较|供者模型|研究|项目|队列|数据集|数据库|图谱|原始|原来|最初|更新前|原图谱|现在|当前|更新后|一共|总共|累计|供者|供体|受试者|参与者|人数|人|独立|唯一|样本量|样本|样品|编号|标识|编码|关联|对应|覆盖|链接|录入|记录|显示|提供|实际|最终|纳入|入组|进入|参与|用于|用到|采用|使用|包含|包括|统计|数据|其中|多少|数量|总数|数目|几|分别|请问|请|告诉我|帮我|查看|查询|查|一下|看|换到|换成|改成|只看|这个|这项|该|这些|那|共有|个|位|名|条|份|例|数|有|总|是|共|里|中|在|了|的|和|及|与|呢|吗|用|到|为|后|前|具|按"
)
_EN = set(
    "how many number count counts size the a and of in on this that there these were was are is do did does have had has been who what about for which to with from total study project studies dataset cohort atlas sample samples gsm gsms donor donors subject subjects participants participant people persons person profiles profile expression cells cell single nucleus nuclei independent unique identifiers identifier codes code id ids included include used use entering entered participate participated contribute contributed used analyzed analysed fitted de deg differential analysis model models actual actually original initial previous before after current now updated linked linkage associated covered coverage show tell me please give get check only switch instead of recorded assigned available involved present part overall all across".split()
)
_PUNCT = rx(r"[\s,.?？。!！、，:：；;（）()\-–—/]+")
_FOLLOW = rx(
    r"^(?:(?:那|这个项目|该研究|这项研究|那这个项目|那么|换成|换到|只看|改成)?(?:供者|供体|样本|样本量|表达谱|差异表达|差异分析|表达模型|原始图谱|现在|当前|更新前|原来)?(?:呢|如何)|(?:what about|how about|and|only|switch to) ?(?:donors?|samples?|profiles?|the original atlas|differential expression|de|now)?)$"
)


@dataclass(frozen=True)
class Intent:
    accession: str
    study: int
    origin: int
    sample: bool
    profile: bool
    model: bool
    original: bool
    linked: bool
    donor: bool


def _parse(text):
    if not isinstance(text, str) or not 0 < len(text) <= 180:
        return
    ids = list(_ACCESSION.finditer(text))
    if len(ids) > 1:
        return
    acc = ids[0][1].upper() if ids else ""
    q = _PUNCT.sub(" ", _ACCESSION.sub(" ", text)).strip()
    if not q:
        return (acc, (), False) if acc else None
    if acc and q.lower() in (
        "换成",
        "改成",
        "换到",
        "改看",
        "只看",
        "呢",
        "how about",
        "switch to",
        "what about",
        "and",
        "only",
    ):
        return acc, (), False
    # Require every word to be part of the count request.
    rest = _CN.sub(" ", q)
    if any(word.lower() not in _EN for word in rest.split()):
        return
    flags = tuple(
        bool(rx.search(q)) for rx in (_SAMPLE, _PROFILE, _MODEL, _ORIGINAL, _LINK, _DONOR)
    )
    if _COUNT.search(q) and any(flags[:3] + flags[-1:]):
        return acc, flags, True
    if _FOLLOW.fullmatch(q):
        return acc, flags, False


def resolve(a, q, h):
    from anchor151 import PREFIX

    if not isinstance(q, str) or not 0 < len(q) <= 180:
        return
    cursor = len(h)
    current = cursor
    flags = None
    # “How many were actually included?” only has a model interpretation
    # after an expression model count. Never infer that from the code total.
    in_model = bool(
        rx(r"实际纳入|实际进入|入组|actually (?:included|used|entered)").search(q)
    ) and not _MODEL.search(q)
    inherited_model = False
    key = ""
    while current - cursor <= 12:
        prefix = PREFIX.match(q)
        j = int(prefix[1] or prefix[2]) - 1 if prefix else cursor - 1
        if prefix and not 0 <= j < cursor:
            return
        parsed = _parse(PREFIX.sub("", q))
        if parsed is None:
            return
        acc, options, count = parsed
        if cursor < current and options and options[2]:
            inherited_model = True
        if not key:
            key = acc
        if flags is None and any(options):
            flags = options
        # An accession by itself is often a filter in an ongoing cell, gene
        # or donor query. Require a chain rooted in a study question before
        # replacing that narrower scope with study-wide totals.
        if acc and (count or options or j < 0):
            break
        if j < 0 or not isinstance(h[j], dict):
            return
        q = h[j].get("question")
        if not isinstance(q, str) or not 0 < len(q) <= 180:
            return
        cursor = j
    else:
        return
    if not key or not flags:
        return
    if in_model and not flags[2]:
        if not inherited_model:
            return
        flags = (*flags[:2], True, *flags[3:])
    matches = [
        x
        for x in a.index.get(key, ())
        if type(x.get("sc")) is int and x["project"].split("/")[-1].upper() == key
    ]
    if len(matches) != 1:
        return
    return Intent(key, matches[0]["sc"], cursor, *flags)


def _models(project):
    items = []
    for contrast in project["contrasts"]:
        all_rows = [m for m in contrast["models"] if m["level"] == "all"]
        if len(all_rows) != 1:
            return None
        m = all_rows[0]
        n, x, y = m["n_donors"], m["n_case"], m["n_ref"]
        if not all(type(v) is int and v > 0 for v in (n, x, y, m["profiles"])):
            return None
        if not (x == y == n if contrast["paired"] else x + y == n):
            return None
        items.append(
            dict(
                case=contrast["case"],
                ref=contrast["ref"],
                tissue=contrast["tissue"],
                paired=contrast["paired"],
                key=m["key"],
                n_case=x,
                n_ref=y,
                n_donors=n,
                profiles=m["profiles"],
            )
        )
    return items


def answer(a, b, q, h, intent):
    from guard89 import guard89
    from differential import service as de

    key = intent.accession
    i = intent.study
    s = a.cat["studies"][i]
    project = de.getdata()["projects"][str(i)]
    if "original_donors" not in s or s["id"] != i or b.S[i]["idx"] != s["idx"]:
        return
    if project["project"].split("/")[-1].upper() != key:
        return
    n, c, linked = s["n"], s["donors"], s["linked"]
    if (n, c, linked) != (project["profiles"], project["donors"], project["linked"]):
        return
    counts = dict(a.metadata[str(s["idx"])]["counts"])
    if counts.get("Donor IDs in atlas", 0) != c:
        return
    models = _models(project)
    if models is None:
        return
    p = a.route(key)
    p["accessions"] = [key]
    zh = p["zh"] = bool(re.search("[一-鿿]", q))

    def t(cn, en):
        return cn if zh else en

    def link(**args):
        return "/study?" + urlencode(dict(id=i, **args))

    d = guard89.prompt(q, h, "entity")
    title = key if len(key) < 30 else project["project"].split("/")[0] + " " + key[:8].lower()
    gsm = counts.get("GEO samples (GSM)")
    samples = counts.get("Sample IDs in atlas")
    repo = counts.get("Repository samples")
    cells, nuclei = (counts.get(k, 0) for k in ("Single cells", "Nuclei"))
    sep = t("，", ", ")
    stop = t("。", ". ")
    original = t(
        f"原始图谱有 {s['original_donors']:,} 个供者编码，关联 {s['original_linked']:,} 条表达谱",
        f"The original atlas recorded {s['original_donors']:,} donor codes linked to {s['original_linked']:,} profiles",
    )
    current = t(
        f"项目有 {c:,} 个供者编码，覆盖 {n:,} 条表达谱中的 {linked:,} 条",
        f"{c:,} study donor codes linked to {linked:,} of {n:,} profiles",
    )
    if linked == n:
        current = t(
            f"项目有 {c:,} 个供者编码，覆盖全部 {n:,} 条表达谱",
            f"{c:,} study donor codes cover all {n:,} profiles",
        )
    if not c:
        current = t(
            f"{n:,} 条表达谱均未关联供者编码", f"None of the {n:,} profiles has a donor code"
        )
    parts = []
    if intent.original:
        if not s["original_donors"]:
            original = t("原始图谱未记录供者编码", "The original atlas had no donor codes")
        parts.append(original)
    if intent.sample:
        desc = []
        if gsm:
            desc.append(t(f"GEO 登记 {gsm:,} 个样本（GSM）", f"{gsm:,} GEO samples (GSMs)"))
        elif repo:
            desc.append(t(f"来源库登记 {repo:,} 个样本", f"{repo:,} repository samples"))
        desc.append(
            t(f"图谱有 {samples:,} 个样本编号", f"{samples:,} atlas sample IDs")
            if samples
            else t("图谱缺少样本编号", "no sample IDs in the atlas")
        )
        parts.append(sep.join(desc))
    if intent.profile and not intent.linked and cells + nuclei == n:
        if cells and nuclei:
            parts.append(
                sep.join(
                    [
                        t(f"{cells:,} 个单细胞", f"{cells:,} single cells"),
                        t(f"{nuclei:,} 个细胞核", f"{nuclei:,} nuclei"),
                    ]
                )
            )
        else:
            current = current.replace(
                "表达谱", "单细胞表达谱" if cells else "细胞核表达谱"
            ).replace("profiles", "single-cell profiles" if cells else "single-nucleus profiles")
    if not intent.model or not models or intent.sample or intent.original:
        parts.append(current)
    else:
        parts.append(t(f"项目共记录 {c:,} 个供者编码", f"The study recorded {c:,} donor codes"))
    summary = stop.join(parts)
    base = dict(
        study=i,
        donor_codes=c,
        linked=linked,
        profiles=n,
        original_donors=s["original_donors"],
        original_linked=s["original_linked"],
        atlas_samples=samples,
        geo_samples=gsm,
        repository_samples=repo,
        donor_source=s["donor_source"],
    )
    records = []

    def add(label, text, url, stats):
        records.append(
            dict(
                id="U" + str(len(records) + 1),
                kind="Study",
                title=label,
                url=url,
                finding=text,
                stats213=stats,
            )
        )

    add(title, summary, link(tab="overview"), base)
    if intent.model:
        if not models:
            parts.insert(
                0,
                t(
                    "本项目未收录供者级差异表达模型",
                    "No donor-level expression model is available for this study",
                ),
            )
        else:
            first = []
            for m in models:
                label = f"{m['case']} vs {m['ref']}"
                if len({x["tissue"] for x in models}) > 1 and m["tissue"]:
                    label = m["tissue"] + " · " + label
                x, y, z = m["n_case"], m["n_ref"], m["n_donors"]
                if m["paired"]:
                    sizes = t(f"{z} 名配对供者", f"{z} paired donors")
                else:
                    sizes = t(f"{x} vs {y} 名供者（共 {z} 名）", f"{x} vs {y} donors ({z} total)")
                text = sizes + t(
                    f"，纳入 {m['profiles']:,} 条表达谱", f", {m['profiles']:,} profiles"
                )
                add(label, text, link(tab="genes", model=m["key"]), m)
                first.append(label + " · " + sizes)
            if len(first) > 3:
                ns = [m["n_donors"] for m in models]
                parts.insert(
                    0,
                    t(
                        f"{len(models)} 项总体差异表达模型分别纳入 {min(ns)}–{max(ns)} 名供者，详见分组证据",
                        f"{len(models)} all-population expression models included {min(ns)}–{max(ns)} donors each",
                    ),
                )
            elif len(first) == 1:
                model = t("总体差异表达模型", "The overall expression model")
                if m["paired"]:
                    msg = t(
                        f"{model}比较了 {z} 名供者的配对样本（{label}，{m['profiles']:,} 条表达谱）",
                        f"{model} used {z} paired donors for {label} ({m['profiles']:,} profiles)",
                    )
                else:
                    msg = t(
                        f"{model}纳入 {z} 名供者（{m['case']} 组 {x} 名，{m['ref']} 组 {y} 名）",
                        f"{model} included {z} donors ({x} {m['case']} and {y} {m['ref']})",
                    )
                parts.insert(0, msg)
            else:
                parts.insert(
                    0,
                    t(
                        f"{len(models)} 项总体差异表达模型的供者数分别为 ",
                        f"Donor counts in the {len(models)} overall expression models · ",
                    )
                    + t("。", " / ").join(first),
                )
    follow = (
        t("有多少样本？", "How many samples?")
        if intent.model
        else t(
            "差异表达模型纳入多少供者？",
            "How many donors entered the differential expression models?",
        )
    )
    if not models:
        follow = ""
    origin = intent.origin
    d.update(
        version="HiMOAgent 213",
        scope=dict(p),
        records=records,
        trace=[dict(role="Study counts", status="ok")],
    )
    d["memory"].update(
        intent="study",
        topic=key,
        from_turn=origin + 1 if origin < len(h) else 0,
        source_turns=[origin + 1] if origin < len(h) else [],
        inherited=[key] if key not in q.upper() else [],
        reset=False,
    )
    d["result"] = dict(
        mode="records",
        answer=title + " · " + stop.join(parts) + stop.strip(),
        evidence=[
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records
        ],
        ids=[r["id"] for r in records],
        next="",
        follow=follow,
    )
    return d


def install(assistant65, b):
    if getattr(assistant65, "_count213", False):
        return
    previous = assistant65.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            h = history or ()
            spec = resolve(assistant65, question, h)
            if spec:
                result = answer(assistant65, b, question, h, spec)
                if result:
                    return result
        return previous(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._count213 = True
