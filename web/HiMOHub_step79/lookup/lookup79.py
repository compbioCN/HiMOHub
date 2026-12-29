"""Resolve catalogue identifiers before answering, without inferring a study from partial IDs."""

from collections import defaultdict
from datetime import datetime, timezone
from functools import wraps
from pathlib import Path
import re
from time import monotonic
from urllib.parse import urlencode

HERE = Path(__file__).resolve().parent
CATALOG = HERE.parents[1] / "HiMOHub_step71/public/catalog.js"
# Convert full-width keyboard characters, leaving scientific superscripts and Greek letters intact.
WIDTH = {i: i - 0xFEE0 for i in range(0xFF01, 0xFF5F)}
WIDTH[0x3000] = 32
PREFIX = r"(?<![A-Za-z0-9])"
END = r"(?![A-Za-z0-9])"
_PUB = r"(?:PMID|PubMed(?:\s+ID)?|(?:https?://)?pubmed\.ncbi\.nlm\.nih\.gov/)"
PUB = re.compile(PREFIX + _PUB + r"\s*[:#=]?\s*([0-9]{1,9})" + END + r"/?", re.I)
DIGITS = re.compile(r"[0-9]{7,8}")
ACC = re.compile(
    PREFIX
    + r"(GSE|GCST|PXD|PRJNA|PRJEB|PRJCA|OMIX|CRA|MTBLS|ST(?=\s*[-:]?\s*\d{6}(?!\d)))\s*[-‐‑–:]?\s*(\d+)"
    + END,
    re.I,
)
ARRAY = re.compile(PREFIX + r"E[\s‐‑–-]+(MTAB|MEXP|GEOD|GEAD)[\s‐‑–-]+(\d+)" + END, re.I)
UUID = re.compile(r"[0-9A-F]{8}(?:-[0-9A-F]{4}){3}-[0-9A-F]{12}")
SHORT = re.compile(r"(?:(?:CELLxGENE|HCA)[/\s-]+)?([a-f0-9]{8})", re.I)
CATID = re.compile(r"HI\d{5}", re.I)
PLAIN = re.compile(r"[\s.,;!?、。；，？!！\[\]（）()]+")
REQUEST = re.compile(
    r"(?<![A-Za-z0-9])(?:stud(?:y|ies)|data ?sets?|cohort|project|title|assays?|papers?|publications?|articles?|accessions?|source|sources|PMID|PubMed|DOI|platfor(?:m|ms)|citation|reference|GEO)(?![A-Za-z0-9])|对应|来源|论文|数据集|项目|出处|文献|题目|标题|哪个研究|哪篇|检索|查找|查询|平台编号",
    re.I,
)
DETAIL = re.compile(
    r"\b(?:expr\w*|design|response|treated|placebo|treatment|donors?|profiles?|cells?|patients?|cases?|controls?|abundan\w*|how many|sample size|significant|compare|comparison|differen\w*|correlat\w*|markers?|cellular|genes?|detec\w*|paired|analyse|analyze|analysis|analyses|findings|results)\b|多少|几个|样本|供[者体]|[个病患]人|表达|上调|下调|配对|对照|治疗|假说|设计|细胞|结果|发现|分析|检出|基因|标记|功能|比较|相关|差异|显著",
    re.I,
)


ARM = re.compile(
    r"\b(?:placebo|pbo|paired|donors?|tofa|tofacitinib|adalimumab|risankizumab)\b|安慰剂|配对|供[者体]|托法替布|阿达木单抗|利生奇珠单抗",
    re.I,
)
SWITCH = re.compile(
    r"\b(?:all|across|global\w*|throughout|different|another|other|new|several|multiple|any|elsewhere|projects|cohorts|datasets|studies|trials|diseases|compare|cross[- ]\w+|atlas[- ]wide|which study|what study)\b|全部|所有|整个|全图谱|全库|其他|别的|不同|跨|另外|换|哪些研究|哪个研究|有哪些项目|多个项目|有几个研究",
    re.I,
)
EXPR = re.compile(
    r"表达|阳性|检出|基因|细胞|\b(?:express\w*|genes?|cells?|markers?|detect\w*|profiles?)\b", re.I
)


def prior_arm(a, cat, q, history):
    """Keep one public study for short arm questions. Never read prior answers."""
    from context66 import RESET, _ordinal

    if (
        not history
        or len(q) > 160
        or not ARM.search(q)
        or EXPR.search(q)
        or SWITCH.search(q)
        or RESET.search(q)
        or _ordinal(q) is not None
        or PUB.search(q)
    ):
        return None
    current = a.route(q)
    if any(
        current[k]
        for k in (
            "accessions",
            "genes",
            "programs",
            "probes",
            "populations",
            "diseases",
            "marker",
            "design",
            "spatial",
            "methyl",
            "overview",
        )
    ):
        return None
    if getattr(current, "unrecognized69", None) or getattr(current, "unsupported_disease", None):
        return None
    for turn in reversed(history[-4:]):
        prior = normalize(turn.get("question", ""))
        stored = turn.get("scope") or {}
        pmids = list(dict.fromkeys(m[1] for m in PUB.finditer(prior)))
        bare, rows = cat.bare(prior.strip(" !?。.,"))
        if len(pmids) > 1:
            return None
        if pmids or bare:
            paper = bare or pmids[0]
            rows = cat.papers.get(paper, [])
            explicit = a.route(PUB.sub(" ", prior))["accessions"] if pmids else []
            if explicit:
                rows = [r for r in rows if key(r) in explicit]
                if set(map(key, rows)) != set(explicit):
                    return None
            studies = list(dict.fromkeys(map(key, rows)))
            if len(studies) != 1:
                return cat.answer(a, q, paper, rows, history, None)
        elif rows:
            studies = list(dict.fromkeys(map(key, rows)))
        elif not ARM.search(prior):
            studies = a.route(prior)["accessions"]
        elif not turn.get("reset") and stored.get("accessions"):
            continue
        else:
            return None
        if len(studies) != 1 or studies[0] not in cat.bykey:
            return None
        if stored.get("accessions") and stored["accessions"] != studies:
            return None
        if any(stored.get(k) for k in ("genes", "programs", "probes", "populations", "diseases")):
            return None
        return studies[0]
    return None


def normalize(q):
    q = q.translate(WIDTH).strip()
    q = ACC.sub(lambda m: m[1].upper() + m[2], q)
    return ARRAY.sub(lambda m: "E-" + m[1].upper() + "-" + m[2], q)


def data_url(q):
    return "/datasets?" + urlencode(dict(q=q))


def row_url(row):
    return (
        "/study?id=" + str(row["sc"]) if row["sc"] is not None else "/assay?idx=" + str(row["idx"])
    )


def key(row):
    return row["project"].rsplit("/", 1)[-1].upper()


class Catalogue:
    def __init__(self, a):
        self.bykey = a.index
        papers = defaultdict(list)
        self.catalogue = {}
        self.prefix = defaultdict(list)
        for k in self.bykey:
            if UUID.fullmatch(k):
                self.prefix[k[:8]].append(k)
        for row in a.cat["rows"]:
            self.catalogue[f"HI{row['idx'] + 1:05d}"] = row
            for pmid in dict.fromkeys(row["pmid"]):
                if pmid.isdigit():
                    papers[pmid].append(row)
        self.papers = dict(papers)

    def bare(self, q):
        """One paper or catalogue ID, even when expanded to more than one study."""
        exact = q.upper()
        if exact in self.bykey:
            return "", self.bykey[exact]
        if exact in self.catalogue:
            return "", [self.catalogue[exact]]
        m = SHORT.fullmatch(q)
        if m and m[1].upper() in self.prefix:
            return "", [row for k in self.prefix[m[1].upper()] for row in self.bykey[k]]
        if m := PUB.fullmatch(q):
            return m[1], self.papers.get(m[1], [])
        if DIGITS.fullmatch(q):
            return q, self.papers.get(q, [])
        if q.isdigit() and "GSE" + q in self.bykey:
            return "", self.bykey["GSE" + q]
        return "", []

    def search(self, q, old):
        q = normalize(q)
        if len(q) > 160:
            return []
        pm, rows = self.bare(q)
        if not rows:
            return [] if pm else old(q)
        labels = list(dict.fromkeys(map(key, rows)))
        where = pm or q
        hits = []
        if len(rows) > 1:
            distinct = f"{len(labels)} projects" if len(labels) > 1 else "1 project"
            hits.append(
                dict(
                    label="PMID " + pm if pm else q.upper(),
                    meta=f"{distinct} · {len(rows)} records",
                    url=data_url(where),
                )
            )
        for r in rows[: 8 - len(hits)]:
            hits.append(
                dict(
                    label=key(r), meta=r["assay"] + (" · PMID " + pm if pm else ""), url=row_url(r)
                )
            )
        return hits

    def answer(self, a, q, pm, rows, history, emit, unknown="", conflict=False):
        zh = bool(re.search(r"[\u3400-\u9fff]", q))
        t = lambda cn, en: cn if zh else en
        names = list(dict.fromkeys(map(key, rows)))
        # A paper linking multiple studies is never treated as the first study.
        selected = names if len(names) == 1 and not conflict else []
        scope = {
            k: [] for k in ("accessions", "genes", "programs", "probes", "populations", "diseases")
        }
        scope.update({k: False for k in ("spatial", "methyl", "marker", "design", "overview")})
        scope.update(zh=zh, accessions=selected, keywords=" ".join(selected))
        topic = "PMID " + pm if pm else ", ".join(names[:3]) or unknown
        records = []

        def add(kind, title, finding, url, **fields):
            records.append(
                dict(
                    id="D" + str(len(records) + 1),
                    kind=kind,
                    title=title,
                    finding=finding,
                    url=url,
                    **fields,
                )
            )

        if conflict:
            text = t(
                f"HiMOHub 的 {topic} 记录与指定的项目编号不一致，请核对编号。",
                f"The study accession does not match the HiMOHub records for {topic}. Check both identifiers.",
            )
            add("Catalogue", topic, text, data_url(pm), pmid=[pm])
        elif not rows:
            text = t(
                f"HiMOHub 未收录与 {topic} 关联的研究。",
                f"No study is linked to {topic} in HiMOHub.",
            )
        else:
            listing = "/datasets?" + urlencode(dict(q=pm or ",".join(names)))
            if len(rows) > 1:
                n, m = len(names), len(rows)
                project = t(f"{n} 个项目", f"{n} project" + ("s" if n != 1 else ""))
                desc = t(f"{project}、{m} 条检测记录", f"{project} and {m} assay records")
                examples = ", ".join(names[:3])
                text = t(f"{topic} 在 HiMOHub 中对应 {desc}", f"{topic} links to {desc} in HiMOHub")
                if n > 1:
                    text += t(
                        f"，包括 {examples}。请选择项目编号查看具体结果。",
                        f", including {examples}. Choose an accession for project-specific results.",
                    )
                else:
                    text += (
                        t("，涵盖 ", " covering ")
                        + ", ".join(r["assay"] for r in rows)
                        + t("。", ".")
                    )
                add(
                    "Catalogue", topic, desc, listing, pmid=[pm] if pm else [], projects=n, assays=m
                )
            for r in rows[:4]:
                k = key(r)
                title = r["project"] + " · " + r["assay"]
                details = []
                if r["sc"] is not None:
                    study = a.b.S[r["sc"]]
                    assert study["idx"] == r["idx"]
                    n, donors = study["n"], study["donors"]
                    details.extend(study["tissue"])
                    details.append(t(f"{n:,} 条表达谱", f"{n:,} profiles"))
                    if donors:
                        details.append(t(f"{donors:,} 个供者 ID", f"{donors:,} donor IDs"))
                details.extend(r["platform"])
                details.extend("PMID " + v for v in r["pmid"])
                if r["doi"]:
                    details.append("DOI " + r["doi"])
                finding = " · ".join([r["title"] or title, *details])
                add(
                    "Study",
                    title,
                    finding,
                    row_url(r),
                    source=r["url"],
                    pmid=r["pmid"],
                    accession=k,
                    assay=r["assay"],
                    registry=r["idx"],
                )
                if len(rows) == 1:
                    label = (
                        title
                        if not pm
                        else t("PMID " + pm + " 对应 " + title, "PMID " + pm + " maps to " + title)
                    )
                    summary = [v for v in details if not pm or v != "PMID " + pm]
                    text = label + " · " + (r["title"] or k)
                    if summary:
                        text += t("。", ". ") + " · ".join(summary)
                    if not r["pmid"] and re.search(r"PMID|PubMed", q, re.I):
                        text += t("。目录中未列出 PMID。", ". No PMID is listed in the catalogue.")
        refs = [
            dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]) for r in records
        ]
        result = dict(
            mode="records" if records else "no_match",
            answer=text,
            ids=[r["id"] for r in records],
            evidence=refs,
            more=[],
            follow="",
            next="",
        )
        memory = dict(
            inherited=[],
            from_turn=None,
            source_turns=[],
            topic=topic,
            reset=bool(history),
            intent="study",
            available=len(history),
            context_turns=0,
        )
        if emit and records:
            emit(dict(phase="database", records=records, scope=scope, memory=memory))
        return dict(
            version="HiMOAgent 79",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            records=records,
            scope=scope,
            memory=memory,
            result=result,
            literature=dict(status="off", items=[]),
            trace=[dict(role="Catalogue", status="ok" if rows else "limited", count=len(records))],
            elapsed=0,
        )

    def resolve(self, a, q, history, emit):
        stripped = q.strip(" !?。.,")
        pm, rows = self.bare(stripped)
        if pm or rows:
            return self.answer(a, q, pm, rows, history, emit), q
        papers = list(dict.fromkeys(m[1] for m in PUB.finditer(q)))
        if len(papers) > 1:
            rows = list({r["idx"]: r for p in papers for r in self.papers.get(p, [])}.values())
            if not rows or any(p not in self.papers for p in papers):
                missing = next(p for p in papers if p not in self.papers)
                return self.answer(a, q, missing, [], history, emit), q
            # Each paper remains explicit; show all exact candidate studies.
            return self.answer(a, q, ", ".join(papers), rows, history, emit), q
        if papers:
            pm = papers[0]
            rows = self.papers.get(pm, [])
            if not rows:
                return self.answer(a, q, pm, rows, history, emit), q
            remaining = PUB.sub(" ", q).strip()
            explicit = a.route(remaining)["accessions"]
            if explicit:
                rows = [r for r in rows if key(r) in explicit]
                if set(map(key, rows)) != set(explicit):
                    return self.answer(a, q, pm, [], history, emit, conflict=True), q
            if len(set(map(key, rows))) != 1:
                return self.answer(a, q, pm, rows, history, emit), q
            target = key(rows[0])
            q = PUB.sub(" " if explicit else " " + target + " ", q).strip()
        elif not REQUEST.search(q) and not re.search(
            r"GSE|E-MTAB|GCST|PXD|MTBLS|PRJ[NE]|E-GEAD", q, re.I
        ):
            return None, q
        detail = re.sub(r"(?i)(?:PMID|PubMed|DOI|平台编号)\s*(?:是|为)?多少", "", q)
        if DETAIL.search(detail):
            return None, q
        p = a.route(q)
        if (
            p["genes"]
            or p["programs"]
            or p["populations"]
            or p["probes"]
            or p["design"]
            or p["marker"]
            or p["diseases"]
            or p["spatial"]
            or p["methyl"]
            or getattr(p, "unrecognized69", None)
        ):
            return None, q
        if not pm:
            if not p["accessions"] or not all(k in self.bykey for k in p["accessions"]):
                return None, q
            tail = PLAIN.sub("", q.upper())
            for k in p["accessions"]:
                tail = tail.replace(k, "")
            if tail and not REQUEST.search(q):
                return None, q
            rows = [r for k in p["accessions"] for r in self.bykey[k]]
        return self.answer(a, q, pm, rows, history, emit), q


def install(agent, release=None):
    from research66 import blocked

    if not hasattr(agent, "lookup79"):
        cat = agent.lookup79 = Catalogue(agent)
        previous = agent.run

        @wraps(previous)
        def run(question, online=False, emit=None, history=(), chart=None):
            started = monotonic()
            q = normalize(question)
            if not blocked(q) and chart is None:
                result, q = cat.resolve(agent, q, history, emit)
                if result is not None:
                    result["elapsed"] = round(monotonic() - started, 3)
                    return result
                old = prior_arm(agent, cat, q, history)
                if isinstance(old, dict):
                    return old
                if old:
                    result = previous(old + " " + q, online, emit, history, chart)
                    memory = result.get("memory")
                    if memory and result.get("scope", {}).get("accessions") == [old]:
                        fields = list(dict.fromkeys([*memory.get("inherited", []), "accessions"]))
                        memory.update(
                            reset=False,
                            from_turn=len(history),
                            source_turns=[len(history)],
                            inherited=fields,
                        )
                    return result
            return previous(q, online, emit, history, chart)

        agent.run = run
    if release and not getattr(release, "lookup79", False):
        old = release.search
        release.search = lambda q: agent.lookup79.search(q, old)
        release.lookup79 = True
    return agent.lookup79


def build(out):
    out.mkdir(exist_ok=True, parents=True)
    js = CATALOG.read_text()

    def patch(before, after):
        nonlocal js
        if js.count(before) != 1:
            raise ValueError(before)
        js = js.replace(before, after)

    patch("datasets:'Study accession or title'", "datasets:'Accession, PMID or title'")
    patch("const q=t.value.trim(),mode=m.value", "const q=normalize79(t.value),mode=m.value")
    patch("const v=t.value.trim(),mode=m.value", "const v=normalize79(t.value),mode=m.value")
    patch("if(s!==seq||t.value.trim()!==v", "if(s!==seq||normalize79(t.value)!==v")
    patch(
        "if(!q||composing||mode==='research'||/[,;，；]/.test(q))return",
        """if(!q||composing||mode==='research')return
   if(mode!=='diseases'&&identifiers79(q).length>1){
     display([{label:'View matching studies',meta:'Dataset browser',url:ur('/datasets',{q})}]);return
   }
   if(/[,;，；]/.test(q))return""",
    )
    patch(
        "if(mode!=='gene')return location.href=ur('/'+mode,{q:v})",
        """if(mode!=='gene')return location.href=ur('/'+mode,{q:v})
   const studies=identifiers79(v)
   if(studies.length>1)return location.href=ur('/datasets',{q:v})""",
    )
    patch(
        "if(chosen)return location.href=chosen.url",
        r"""if(studies.length||/^\d{4,6}$/.test(v)){
       const record=rows.find(t=>/^\/(?:study|assay|datasets)\?/.test(t.url))
       if(record&&(studies[0]?.startsWith('PMID:')||/^\d+$/.test(v)||/^HI\d{5}$/i.test(v)||/^((?:CELLxGENE|HCA)[-\s/]+)?[0-9a-f]{8}$/i.test(v)||record.url.startsWith('/datasets?')))return location.href=record.url
       if(!chosen)return location.href=ur('/datasets',{q:v})
     }
     if(chosen)return location.href=chosen.url""",
    )
    patch(
        "function dataset30(){",
        (HERE / "search79.js").read_text()
        + "\nfunction dataset30(){\n const test79=identifierFilter79(cat.rows)",
    )
    patch("const matches=search68(p.q)", "const matches=test79(p.q)")
    patch("if(!matches(t.codes,t.text)||p.system", "if(!matches(t)||p.system")
    target = out / "catalog.js"
    tmp = out / "catalog.tmp.js"
    tmp.write_text(js)
    tmp.replace(target)
