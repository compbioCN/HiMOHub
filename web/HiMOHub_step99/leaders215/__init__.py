"""Local, model-specific treatment results. No refitting and no pooling across sites."""

from pathlib import Path
from functools import lru_cache, wraps
import json, re
from . import index215 as index

HERE = Path(__file__).resolve().parent


def rx(value):
    return re.compile(value, re.I)


_WHICH = rx(
    r"(?:哪些|什么|哪几个|哪几种|哪一个|哪个|列出|列举|列一下|给我|展示).{0,22}?(?:基因|转录本|DEGs?)|(?:差异基因|差异表达基因|基因|转录本|DEGs?).{0,8}(?:有哪些|是哪些|是什么|列表)|\b(?:which|what|name|show|list|give|report|identify|top)\b.{0,50}?\b(?:genes?|transcripts?|DEGs?)\b|\b(?:DEGs?|differentially expressed genes?)\s+(?:in|after|following|from)\b"
)
_THERAPY = rx(
    r"(?:治疗|用药|干预)(?:之后|以?后|期间|前后|效果|第|改变)|(?:在|接受).{0,12}后|\b(?:treated|before and after|after|following|during|on|with|therapy|treatment|post[- ]treatment|versus baseline|vs\.? baseline)\b"
)
_EXTRA = rx(r"治疗(?:之后|以后|期间)|\b(?:following|after) (?:the )?(?:therapy|treatment)\b")
_BLOCK = rx(
    r"治疗建议|预测|生存|疗效|响应者|应答者?|反应者|对照组|与对照|治疗反应|临床结局|相互作用|交互作用|共表达|共同上调|共同下调|共同变化|共同差异|共用|通路|富集|相关性|相关基因|因果|标志基因|用药组.*(?:与|和|相比).*安慰剂|安慰剂.*(?:相比|对比)|相比安慰剂|显著性阈值|原始[ ]*P|健康|正常对照|非皮损|炎症区|未治疗|排除|剔除|除了|不看|不要|男性|女性|儿童|年龄|\b(?:advice|recommend\w*|predict\w*|controls?|outcomes?|biomarkers?|markers?|respon(?:ders?|se)|non[- ]?responders?|survival|clinical benefit|efficacy|pathways?|enriched|enrichment|regulators?|targets?|associated|correlat\w*|interact\w*|causal|healthy|unaffected|lesional vs|uninflamed|non[- ]?lesional|untreated|vs\.? placebo|versus placebo|compared (?:with|to) placebo|placebo[- ]controlled|unpaired|independent|shared|common|consistently|overlap\w*|pool\w*|across diseases|raw p|nominal|not|exclude\w*|excluding|without|women|male|female|men|children|aged?|sex|co[- ]express\w*)\b|(?:p|q|fdr|bh)\s*[<>=≤≥]|\btop\s*\d+|前\s*\d+"
)
_UP = rx(r"上调|升高|增加|高表达|\b(?:increas\w*|higher|up[- ]?regulat\w*|induced|rose)\b")
_DOWN = rx(r"下调|降低|下降|减少|低表达|\b(?:decreas\w*|lower|down[- ]?regulat\w*|reduced|fell)\b")


def resolve(a, q):
    if (
        not isinstance(q, str)
        or len(q) > 260
        or not _WHICH.search(q)
        or not _THERAPY.search(q)
        or _BLOCK.search(q)
    ):
        return
    from anchor151 import PREFIX
    import agent70 as c

    if PREFIX.match(q) or c.EXCLUDE.search(q) or c.CELL_TYPES.search(q):
        return
    query = _EXTRA.sub("after treatment", q)
    plan = c.parse(query)
    if (
        plan.kind != "therapy"
        or plan.unknown
        or plan.pair < 0
        or not (plan.drugs or c.TREAT.search(query))
    ):
        return
    p = a.route(query)
    if p["genes"] or p.unsupported_disease or not c.active(p, plan):
        return
    if len(p["accessions"]) > 1 or len(p["diseases"]) > 1 or not (p["accessions"] or p["diseases"]):
        return
    if len(p["populations"]) > 1 or len(p.subtypes) > 1 or len(p.tissues) > 1 and not plan.sites:
        return
    if p["accessions"] and not any(
        x.get("assay") == "sc/snRNA" for x in a.index.get(p["accessions"][0], ())
    ):
        return
    direction = "both"
    if bool(_UP.search(q)) != bool(_DOWN.search(q)):
        direction = "higher" if _UP.search(q) else "lower"
    return p, plan, direction


@lru_cache(maxsize=1)
def _load(stamp):
    path = HERE / "leaders.json"
    data = json.loads(path.read_bytes())
    if (
        data.pop("content") != index.digest(data)
        or data["version"] != 215
        or index.stat(path) != stamp
    ):
        raise ValueError("Invalid treatment index")
    return data


def _selected(b, rows, models, direction):
    # The full public release and enumeration are checked on every matched
    # request. Only file digests are cached, keyed by inode, mtime and ctime.
    data = _load(index.stat(HERE / "leaders.json"))
    if index.release() != data["files"] or index.universe(models) != data["order"]:
        raise ValueError("Different treatment model release")
    out = []
    for row in rows:
        item = data["models"][row["key"]]
        path, meta = index.model(b, row)
        if item["meta"] != meta or index.fingerprint(path) != item["sha256"]:
            raise ValueError("Treatment model changed")
        hits = item["higher"] + item["lower"]
        if row["hits"] != hits or row["genes"] != item["tested"]:
            raise ValueError("Treatment count mismatch")
        if direction == "both":
            top = sorted(
                item["higher_genes"] + item["lower_genes"],
                key=lambda v: (v["q"], v["p"], v["gene"]),
            )[:3]
        else:
            top = item[direction + "_genes"]
            hits = item[direction]
        out.append(
            dict(
                key=row["key"],
                tested=item["tested"],
                higher=item["higher"],
                lower=item["lower"],
                minimum_q=item["minimum_q"],
                shown_hits=hits,
                leaders=[dict(v) for v in top],
            )
        )
    return out


def _q(n):
    # A passing q just below the threshold should not display as 0.05.
    if not n:
        return "0"
    for digits in (3, 5, 8, 12, 17):
        s = f"{n:.{digits}g}"
        if (float(s) < 0.05) == (n < 0.05) and not (n < 1 and float(s) == 1):
            return s
    return str(n)


def result(a, b, q, h, p, plan, direction):
    import agent70 as c
    from guard89 import guard89

    models = [r for r in c.catalog() if c.therapy(r)]
    rows = [r for r in models if c.relevant(a, p, plan, r)]
    rows.sort(
        key=lambda r: (
            c.accession(r),
            r["dx"],
            r["tissue"],
            r["label"],
            c.therapy(r),
            c.visits(r["case"]),
            r["key"],
        )
    )

    def t(cn, en):
        return cn if p["zh"] else en

    d = guard89.prompt(q, h, "entity")
    d.update(
        version="HiMOAgent 215",
        scope=dict(p),
        trace=[dict(role="Paired treatment models", status="ok")],
    )
    title = " · ".join([*p["accessions"], *p["diseases"], *p["populations"]])
    d["memory"].update(intent="donor", topic=title, from_turn=0, source_turns=[], reset=True)
    z = d["result"]
    if not rows:
        z["answer"] = (
            title
            + " · "
            + t(
                "当前筛选没有治疗后与同一供者基线配对的基因模型。",
                "No donor-paired gene model matches this treatment and baseline selection.",
            )
        )
        return d
    if len(rows) > 8:
        z["answer"] = t(
            "匹配到多个细胞群。请指定一个细胞大类或亚群。",
            "Several populations match. Choose a single cell class or subtype.",
        )
        return d
    try:
        found = _selected(b, rows, models, direction)
    except (KeyError, ValueError, IndexError, TypeError, OSError):
        d["trace"][0]["status"] = "unavailable"
        z["answer"] = t(
            "模型索引和原始结果无法核对，暂不列出基因。",
            "The original model tables could not be verified. Gene rankings are unavailable.",
        )
        return d
    k = len(rows)
    success = sum(v["shown_hits"] > 0 for v in found)
    kind = {
        "both": t("差异", "differentially expressed"),
        "higher": t("上调", "upregulated"),
        "lower": t("下调", "downregulated"),
    }[direction]
    criterion = t("各模型单独按 BH q < 0.05 筛选。", "Each model uses BH q < 0.05.")
    head = (
        (
            t(
                f"{k} 个模型中，{success} 个检出{kind}基因。",
                f"{success} of {k} models had {kind} genes.",
            )
            if k > 1
            else t(
                f"检出 {found[0]['shown_hits']:,} 个{kind}基因。",
                f"{found[0]['shown_hits']:,} {kind} gene"
                + ("s" if found[0]["shown_hits"] != 1 else "")
                + ".",
            )
        )
        if success
        else t(f"未检出通过校正的{kind}基因。", f"No {kind} genes passed correction.")
    )
    if k > 1 and len({r["project"] for r in rows}) == 1:
        head = c.accession(rows[0]) + " · " + head
    lines = [
        head
        + " "
        + criterion
        + t(
            "变化方向均为随访相对同一供者的基线。",
            " Changes are follow-up versus baseline in the same donors.",
        )
    ]
    if success:
        lines.append(
            t(
                "每个模型按 q、P 依次列出最多 3 个基因，括号内为 log₂FC 和 BH q。",
                "Up to 3 genes per model, ranked by q then P (log₂FC, BH q).",
            )
        )
    if {c.therapy(r) for r in rows} >= {"tofacitinib", "placebo"}:
        lines.append(
            t(
                "用药组和安慰剂组各自与本组基线比较。",
                "Active treatment and placebo are each compared with their own baseline.",
            )
        )
    for j, (r, v) in enumerate(zip(rows, found), 1):
        name = c.label(p, r)
        study = c.accession(r)
        badge = study + " · " + name
        label = badge if len({r0["project"] for r0 in rows}) > 1 or k == 1 else name
        summary = t(f"{v['tested']:,} 个受检", f"{v['tested']:,} tested")
        if v["shown_hits"]:
            if direction == "both":
                summary += t(
                    f"，{v['higher']:,} 个上调、{v['lower']:,} 个下调",
                    f", {v['higher']:,} higher, {v['lower']:,} lower",
                )
            else:
                summary += t(f"，{v['shown_hits']:,} 个{kind}", f", {v['shown_hits']:,} {kind}")
            summary += " · " + ", ".join(
                f"{x['gene']} ({x['effect']:+.3g}, {_q(x['q'])})" for x in v["leaders"]
            )
        elif v["higher"] + v["lower"]:
            summary += t(f"，无{kind}基因通过", f", no {kind} genes passed")
        else:
            summary += t(
                f"，无基因通过，最低 q={_q(v['minimum_q'])}",
                f", none passed, lowest q={_q(v['minimum_q'])}",
            )
        lines.append(label + " · " + c.count(p, r) + " · " + summary)
        href = r["url"] + "&reverse71=0"
        note = r["case"] + " − " + r["ref"] + " · " + c.count(p, r) + " · " + r["tier"]
        fields = (
            "key",
            "cid",
            "project",
            "source",
            "case",
            "ref",
            "tissue",
            "level",
            "label",
            "paired",
            "n_donors",
            "n_case",
            "n_ref",
            "tier",
        )
        stats = dict(gene="", drug=c.therapy(r), **{key: r[key] for key in fields})
        d["records"].append(
            dict(
                id="T" + str(j),
                kind="Clinical contrast",
                title=badge,
                finding=note,
                url=href,
                stats=stats,
                leaders215=v,
            )
        )
    d["leaders215"] = dict(direction=direction, models=k, passing_models=success)
    follow = t("这个研究的对照是谁？", "What was the reference group?")
    if getattr(a, "_therapy211", False):
        import therapy211

        if not therapy211.resolve(a, follow, [dict(question=q, reset=True)]):
            follow = ""
    else:
        follow = ""
    z.update(
        mode="records",
        answer="\n".join(lines),
        ids=[r["id"] for r in d["records"]],
        evidence=[c.detail(r) for r in d["records"]],
        next="",
        follow=follow,
    )
    return d


def install(a, b):
    if getattr(a, "_leaders215", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            spec = resolve(a, question)
            if spec:
                return result(a, b, question, history or (), *spec)
        return old(question, online, emit, history, chart)

    a.run = run
    a._leaders215 = True
