"""Resolve broad lineage requests against actual public donor models."""

from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent

# Display only classes represented in the current model selection. These menus
# are for navigation. No pool, synthetic aggregate or new inference is created.
MYELOID = (
    "Monocytes / macrophages",
    "Dendritic cells",
    "Neutrophils",
    "Mast cells",
    "Eosinophils",
    "Basophils",
    "Microglia",
)
LYMPHOID = (
    "T cells",
    "B cells",
    "Natural killer cells",
    "Plasma cells / plasmablasts",
    "Innate lymphoid cells",
)
GROUPS = {
    "myeloid": MYELOID,
    "lymphoid": LYMPHOID,
    "stromal": ("Fibroblasts", "Mural cells", "Adipocytes", "Stellate cells", "Chondrocytes"),
    "granulocyte": ("Neutrophils", "Eosinophils", "Basophils"),
    "innate": MYELOID + ("Natural killer cells", "Innate lymphoid cells"),
    "immune": MYELOID + LYMPHOID,
}
CN = {
    "Monocytes / macrophages": "单核细胞 / 巨噬细胞",
    "Dendritic cells": "树突状细胞",
    "Neutrophils": "中性粒细胞",
    "Mast cells": "肥大细胞",
    "Eosinophils": "嗜酸性粒细胞",
    "Basophils": "嗜碱性粒细胞",
    "Microglia": "小胶质细胞",
    "T cells": "T 细胞",
    "B cells": "B 细胞",
    "Natural killer cells": "自然杀伤细胞",
    "Innate lymphoid cells": "先天淋巴细胞",
    "Plasma cells / plasmablasts": "浆细胞 / 浆母细胞",
    "Fibroblasts": "成纤维细胞",
    "Mural cells": "血管壁细胞",
    "Adipocytes": "脂肪细胞",
    "Stellate cells": "星状细胞",
    "Chondrocytes": "软骨细胞",
}
BROAD = re.compile(
    r"(?P<innate>先天免疫细胞|固有免疫细胞|\binnate[\s-]+immune[\s-]+cells?\b)"
    r"|(?P<myeloid>髓系(?:细胞|谱系)?|髓样细胞|\bmyeloid(?:[\s-]+(?:cells?|lineages?|populations?))?\b)"
    r"|(?P<immune>免疫细胞|白细胞(?!介素)|\bimmune[\s-]+(?:cells?|lineages?|populations?)\b|\bleu[ck]ocytes?\b)"
    r"|(?P<stromal>间质细胞|基质细胞|\bstromal[\s-]+(?:cells?|lineages?|populations?)\b)"
    r"|(?P<lymphoid>淋巴(?:细胞|系细胞)|\blymphoid[\s-]+cells?\b|\blymphocytes?\b)"
    r"|(?P<granulocyte>粒细胞|\bgranulocytes?\b)",
    re.I,
)
NOT_CELL = re.compile(
    r"髓系(?:白血病|肿瘤|瘤)|髓样(?:白血病|癌)|白细胞介素|免疫细胞化学|髓系来源抑制|髓系抑制|\bmyeloid[\s-]+(?:leuka?emia|leukemia|malignancy|neoplasm|derived|suppressor)|\b(?:leuko|leuco)cyte[\s-]+(?:antigen|count)\b",
    re.I,
)
OUTSIDE = re.compile(
    r"诊断|用药|治疗方案|剂量|机制|假说|设计|文献|论文|空间|蛋白|通路|富集|甲基化|相关性|构成|比例|占比|拟时序|共表达|肿瘤微环境|药物|细胞通讯|\b(?:mechanis\w*|protein\w*|proportions?|fractions?|percentages?|composition|drug|dose|diagnos\w*|hypoth\w*|literature|publications?|paper\w*|pubmed|pathway\w*|correlation|coexpression|spatial|methylation|enrichment|bulk|microarray|communication|markers?|pseudotime)\b",
    re.I,
)
COMPLEX = re.compile(
    r"排除|不要|不是|剔除|忽略|治疗|配对|疾病活动|随访|药物|病灶|非健康|非免疫细胞|非髓系|互换|反转|\b(?:paired|unpaired|excluding|exclu[ds]\w*|treated|treatment|therapy|placebo|response|follow[\s-]*up|without|unhealthy|except|exclude|reverse|swap|not\s+in|non[\s-]*(?:immune|myeloid|stromal))\b",
    re.I,
)
EXPR = re.compile(
    r"表达|供者|差异|显著|上调|下调|升高|降低|高于|对照|比较|参照|\b(?:express\w*|donors?|differen\w*|higher|lower|increase\w*|decrease\w*|significant|upregulat\w*|downregulat\w*|versus|compared|controls?|vs)\b",
    re.I,
)
SWITCH = re.compile(
    r"^(?:换|改|只|再|那|看|比较|切换|what about|how about|now|only|instead|in |show |switch|and |use |try )|呢[?？。 ]*$",
    re.I,
)
CHINESE = re.compile("[一-鿿]")
REVERSE = re.compile(
    r"(?<!与)(?<!比)(?<!较)(?:健康(?:对照组?|供者|人)|研究对照)(?:较|比|相对|相较|相比)|\b(?:healthy|study)[ -]controls?\s+(?:compared|above|versus|vs\.?|against|minus|than|higher|lower)\b",
    re.I,
)
SIMPLE_REPLY = re.compile(
    r"^(?:只看|再看|那|看|换成|改为|选择|我选|用|what about |how about |only |show |use |in |select )?",
    re.I,
)


def install(agent):
    if getattr(agent, "_population102", False):
        return
    import free86, clinical70, scope85, scoped71
    from context66 import RESET, _ordinal
    from direction87 import direction87
    from guard89 import guard89

    old = agent.run

    def normal(text):
        return free86.normalize(text)

    def parse(text):
        if (
            len(text) > 450
            or free86.blocked(text)
            or scope85.DANGER.search(text)
            or scoped71.CLINIC.search(text)
        ):
            return
        if OUTSIDE.search(text) or _ordinal(text) is not None:
            return
        p = agent.route(text)
        if (
            p["design"]
            or p["programs"]
            or p["probes"]
            or p["marker"]
            or p["spatial"]
            or p["methyl"]
        ):
            return
        return p

    def handback(q, h, zh, cn, en):
        d = guard89.prompt(q, h, "entity")
        d["version"] = "HiMOAgent 102"
        d["result"]["answer"] = cn if zh else en
        return d

    def scope(q, h, chart, p):
        # Read only validated chart filters and user turns, never claims,
        # assistant text, model identifiers or disease keys from client history.
        ref = free86.reference(q)
        gene = p["genes"]
        ds = p["diseases"]
        ts = p.tissues
        prev = None
        broad_only = not BROAD.sub("", q).strip("?？.。! ")
        follow = not (gene and ds) and (SWITCH.search(q) or broad_only or (not gene and not ds))
        if chart and chart.get("kind") == "gene":
            prev = agent.views71.validate(chart).copy()
        elif follow and not RESET.search(q) and h:
            # A reset starts a new topic at the reset turn itself. Query text
            # on that turn remains usable, but even an empty reset bars older text.
            for i in range(len(h) - 1, -1, -1):
                text = h[i].get("question", "")
                if h[i].get("reset") or RESET.search(text):
                    seed = RESET.sub("", text).lstrip(",.，。:：!?？ ")
                    h = ([dict(h[i], question=seed, reset=False)] if seed else []) + list(
                        h[i + 1 :]
                    )
                    break
            prev = guard89.prior(agent, h, None, 0)
            if not prev:
                for t in reversed(h[-6:]):
                    if t.get("reset"):
                        break
                    text = normal(t["question"])
                    info = parse(text)
                    if (
                        info is None
                        or info["accessions"]
                        or COMPLEX.search(text)
                        or RESET.search(text)
                    ):
                        break
                    if not (
                        info.want_donor
                        or info["genes"]
                        or info["diseases"]
                        or SWITCH.search(text)
                        or BROAD.search(text)
                    ):
                        break
                    gene = gene or info["genes"]
                    ds = ds or info["diseases"]
                    ts = ts or info.tissues
                    ref = ref or free86.reference(text)
                    if info["genes"] and info["diseases"]:
                        break
        if prev:
            gene = gene or [prev["gene"]]
            ds = ds or agent.views71.context(prev)[2]
            ref = ref or prev["category"]
            if not ts and prev["site70"] != "any":
                ts = (prev["site70"],)
        if (
            len(gene) != 1
            or not 1 <= len(ds) <= 3
            or len(ts) > 1
            or ref not in ("", "healthy", "control")
        ):
            return
        if not (p.want_donor or ref or prev or follow or EXPR.search(q)):
            return
        template = dict(kind="gene", ids="", tech="", has="", pair70="any")
        if prev:
            template.update(prev)
            if ref != "control":
                template.pop("exclude87", None)
        template.update(
            gene=gene[0], level="class", site70=ts[0] if ts else "any", category=ref or "control"
        )
        template.pop("cell84", None)
        if REVERSE.search(q):
            template["reverse71"] = "1"
        return [
            (dx, agent.views71.validate(dict(template, dx=agent.dx[dx]["disease_id"]))) for dx in ds
        ]

    def plan(q, h, chart):
        matches = list(BROAD.finditer(q))
        if not matches or NOT_CELL.search(q):
            return
        p = parse(q)
        if (
            p is None
            or chart is not None
            and (not isinstance(chart, dict) or chart.get("kind") != "gene")
        ):
            return
        # An explicitly resolved T/B lymphocyte, named granulocyte or specific
        # subtype is not a request for the parent group.
        zh = bool(CHINESE.search(q))
        if p["populations"] or p.subtypes:
            for m in matches:
                if re.match(r"^\s*(?:and |or |和|、|以及)", q[m.end() :], re.I) and (
                    p.want_donor or EXPR.search(q)
                ):
                    return handback(
                        q,
                        h,
                        zh,
                        "请先指定一种细胞类型。",
                        "Please select a single cell type first.",
                    )
            return
        if (
            not h
            and not chart
            and not (EXPR.search(q) or p.want_donor or p["genes"] or SWITCH.search(q))
        ):
            return
        if p.unsupported_disease or (
            not p["diseases"] and not h and not chart and p["genes"] and not p["accessions"]
        ):
            if guard99.check(agent, q, h, known):
                return
        if not p["diseases"] and (p.unsupported_disease or guard99.clinical.search(q)):
            return guard89.prompt(q, h, "disease")
        if (
            len({m.lastgroup for m in matches}) != 1
            or COMPLEX.search(q)
            or p["accessions"]
            or p.treatment
            or re.search(
                r"\b(?:immune|stromal|myeloid|lymphoid)\s+(?:and|or)\s+(?:immune|stromal|myeloid|lymphoid)\b",
                q,
                re.I,
            )
        ):
            return handback(
                q,
                h,
                zh,
                "请指定单一细胞类型及比较组。",
                "Please specify a single cell type and comparison.",
            )
        try:
            contexts = scope(q, h, chart, p)
        except (KeyError, ValueError, TypeError):
            contexts = None
        if not contexts:
            return handback(
                q,
                h,
                zh,
                "请指定基因、疾病和对照组，再选择具体细胞类型。",
                "Specify the gene, disease and comparator to see matching cell types.",
            )
        labels = GROUPS[matches[0].lastgroup]
        represented = {}
        for dx, v in contexts:
            rows = scope85.subset(
                agent.views71, v, clinical70.query(gene=v["gene"], dx=v["dx"])["rows"]
            )
            represented[dx] = {
                r["label"] for r in rows if not (v.get("exclude87") and scope85.healthy(r))
            }
        return contexts, labels, represented, zh

    def caption(contexts, zh):
        v = contexts[0][1]
        parts = [v["gene"], " / ".join(d for d, _ in contexts)]
        if v["site70"] != "any":
            parts.append(v["site70"])
        if "exclude87" in v:
            parts.append(
                "排除明确健康对照" if zh else "Study controls excluding explicitly healthy controls"
            )
        elif v["category"] == "healthy":
            parts.append("健康对照" if zh else "Healthy controls")
        else:
            parts.append("研究对照" if zh else "Study controls")
        if "reverse71" in v:
            parts.append("反向" if zh else "Reversed")
        return " · ".join(parts)

    def choices(plan):
        contexts, labels, represented, zh = plan
        available = []
        for label in labels:
            coverage = [dx for dx, _ in contexts if label in represented[dx]]
            if not coverage:
                continue
            name = CN[label] if zh else label
            title = name + (" · " + " / ".join(coverage) if len(coverage) < len(contexts) else "")
            prompt = ("查看" if zh else "Show ") + name + " · " + caption(contexts, zh)
            available.append(dict(label=title, prompt=prompt, population=label, diseases=coverage))
        return available

    def clarify(q, h, plan):
        contexts, labels, represented, zh = plan
        options = choices(plan)
        d = guard89.prompt(q, h, "entity")
        d["version"] = "HiMOAgent 102"
        d["scope"].update(genes=[contexts[0][1]["gene"]], diseases=[dx for dx, _ in contexts])
        d["memory"].update(reset=not options)
        if options:
            text = (
                "请选择已检验的细胞类型。"
                if zh
                else "Choose a cell type tested in these donor comparisons."
            )
        else:
            text = (
                "这些供者比较中没有检验该基因的对应细胞类型。"
                if zh
                else "No matching cell type was tested for this gene in these donor comparisons."
            )
        d["result"].update(answer=caption(contexts, zh) + " · " + text, options102=options)
        return d

    def selected(q, h, chart):
        if not h or h[-1].get("reset") or len(q) > 220:
            return
        text = normal(h[-1]["question"])
        if not BROAD.search(text):
            return
        if free86.blocked(q) or scope85.DANGER.search(q) or scoped71.CLINIC.search(q):
            return
        prior = plan(text, h[:-1], chart)
        if not isinstance(prior, tuple):
            return
        contexts, labels, represented, zh = prior
        typed = SIMPLE_REPLY.sub("", q, count=1).rstrip("呢?？.。! ").strip().casefold()
        match = next((x for x in choices(prior) if normal(x["prompt"]) == q), None)
        label = (
            match["population"]
            if match
            else next((s for s in labels if typed in (s.casefold(), CN[s].casefold())), None)
        )
        if not label:
            p = parse(q)
            if (
                p is None
                or len(p["populations"]) != 1
                or p["genes"]
                or p["diseases"]
                or p.tissues
                or p.subtypes
                or p["accessions"]
            ):
                return
            if (
                p["populations"][0] not in labels
                or free86.reference(q)
                or COMPLEX.search(q)
                or EXPR.search(q)
            ):
                return
            label = p["populations"][0]
        answers = []
        for dx, v in contexts:
            view = agent.views71.validate(dict(v, cell84=label))
            answers.append(
                direction87.describe(agent, "显示结果" if zh else "Show results", view, h, len(h))
            )
        d = answers[0]
        d["version"] = "HiMOAgent 102"
        if len(answers) == 1:
            return d
        # Separate dossiers, including empty ones. Do not silently pool across diagnoses.
        texts = []
        records = []
        facts = []
        trace = []
        for (dx, _), answer in zip(contexts, answers):
            texts.append(answer["result"]["answer"])
            trace.extend(answer["trace"])
            for i, r in enumerate(answer["records"]):
                rec = dict(r, id="V" + str(len(records) + 1), disease=dx)
                records.append(rec)
                if i < 2:
                    facts.append(
                        dict(
                            id=rec["id"],
                            label=dx + " · " + r["title"],
                            text=r["finding"],
                            url=r["url"],
                        )
                    )
        d.pop("view71", None)
        d["scope"]["diseases"] = [dx for dx, _ in contexts]
        d["memory"]["topic"] = caption(contexts, zh)
        d.update(records=records, trace=trace)
        d["result"].update(
            mode="records" if records else "no_match",
            answer="\n".join(texts),
            evidence=facts,
            ids=[r["id"] for r in records],
        )
        return d

    import guard99

    known = guard99.titles(agent)

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and isinstance(question, str):
            q = normal(question)
            if BROAD.search(q) or (history and BROAD.search(str(history[-1].get("question", "")))):
                prior = selected(q, history, chart)
                if prior:
                    return prior
                candidate = plan(q, history, chart)
                if isinstance(candidate, dict):
                    return candidate
                if candidate:
                    return clarify(q, history, candidate)
        return old(question, online, emit, history, chart)

    agent.run = run
    agent._population102 = True


def build(out=HERE / "public", source=None):
    """Patch the last candidate agent65.js without replacing earlier UI work."""
    source = Path(source) if source else HERE.parents[1] / "HiMOHub_step93/public"
    target = Path(out)
    code = (source / "agent65.js").read_text()
    anchor = "   if(data.panel88)bind88(root,data)"
    if code.count(anchor) != 1:
        raise ValueError("agent65.js render hook changed")
    if "options102" not in code:
        code = code.replace(anchor, anchor + "\n" + (HERE / "options102.js").read_text())
    subprocess.run(["node", "--check"], input=code, text=True, check=True)
    target.mkdir(exist_ok=True, parents=True)
    (target / "agent65.js").write_text(code)
