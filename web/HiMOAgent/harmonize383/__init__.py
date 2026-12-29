"""Cross-study descriptive counts and reproducible links. Neither meta-analysis nor replication calls."""

from pathlib import Path
from functools import wraps
from hashlib import sha256
from urllib.parse import urlencode
import re
from . import scope
import compare379
import consistency382 as table
from workflows356 import replace

D = Path(__file__).resolve().parent


def answer(a, q, h, s, online, emit):
    if isinstance(s, compare379.scope.State):
        return compare379.answer(a, q, h, s, online, emit)
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    t = lambda z, en: z if zh else en
    ctx = dict(
        genes=[],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE134809", "GSE266616"],
        zh=zh,
    )
    params = dict(scope=s.scope, criterion=s.criterion, support=s.support, direction=s.direction)
    info = table.summary()
    chosen = table.query(**params, limit=6)
    base = info["primary_q" if s.scope == "primary_q" else "counts"]
    c = chosen["selected"]
    n = chosen["matches"]
    symbols = [v["symbol"] for v in chosen["rows"]]
    query = urlencode(params)
    preview = "、".join(symbols) if zh else ", ".join(symbols)
    url = (
        "/study?id=44&tab=genes&gene="
        + (chosen["rows"][0]["gene"] if n else "S100A8")
        + "#cross382?"
        + query
    )
    tab = "/api/ileal382/comparison.tsv?" + query
    desc = (
        t("GSE134809 主模型 BH q < 0.05 的 104 个基因", "104 GSE134809 primary hits at BH q < 0.05")
        if s.scope == "primary_q"
        else t("两项均检验的 10,744 个基因", "10,744 genes tested in both studies")
    )
    key = s.criterion
    label = {
        "both": t("均有检验", "tested in both"),
        "same": t("同向", "in the same direction"),
        "opposite": t("方向相反", "in opposite directions"),
        "p": t("同向且两项原始 P < 0.05", "same direction and both raw P < 0.05"),
        "q": t("同向且两项 BH q < 0.05", "same direction and both BH q < 0.05"),
        "both_p": t("两项原始 P < 0.05", "both raw P < 0.05"),
        "both_q": t("两项 BH q < 0.05", "both BH q < 0.05"),
        "opposite_p": t("反向且两项原始 P < 0.05", "opposite directions and both raw P < 0.05"),
        "opposite_q": t("反向且两项 BH q < 0.05", "opposite directions and both BH q < 0.05"),
        "all": t("索引基因", "indexed"),
        "missing": t("缺少至少一项检验", "missing at least one test"),
    }[key]
    if key in ("all", "missing") and s.scope == "all":
        desc = t("索引中的 25,870 个基因", "25,870 indexed genes")
    if s.direction != "all":
        up = t("均升高", "both higher") if s.direction == "up" else t("均降低", "both lower")
        label = (
            label.replace(t("同向", "same direction"), up).replace("in the same direction", up)
            if key != "same"
            else up
        )
    desc2 = {
        "all": "",
        "same": t("两个敏感性模型均与主模型同向", "both sensitivity fits agree in sign"),
        "q": t(
            "两个敏感性模型均与主模型同向且各自 BH q < 0.05",
            "both sensitivity fits agree in sign with primary and each has BH q < 0.05",
        ),
        "missing": t("敏感性模型缺检验", "incomplete sensitivity coverage"),
    }[s.support]
    if desc2:
        label += t("，且", " and ") + desc2
    if key == "both" and not desc2:
        first = t(
            f"{desc}中，{c['same']:,} 个同向，{c['opposite']:,} 个反向。",
            f"Of {desc}, {c['same']:,} agree and {c['opposite']:,} differ in direction. ",
        )
    else:
        first = t(f"{desc}中，{n:,} 个{label}。", f"Of {desc}, {n:,} meet the filter ({label}). ")
    if key == "missing":
        second = t(
            f"仅前者检验 {c['atlas_only']:,} 个，仅后者检验 {c['s362_only']:,} 个，两者均未检验 {c['neither']:,} 个。",
            f"Tested only in GSE134809, {c['atlas_only']:,}. Only in GSE266616, {c['s362_only']:,}. Neither, {c['neither']:,}.",
        )
    elif key == "both_p":
        second = t(
            f"其中 {c['same']:,} 个同向，{c['opposite']:,} 个反向。",
            f"{c['same']:,} agree and {c['opposite']:,} differ in direction.",
        )
    elif key == "both" and not desc2 or key == "same":
        second = t(
            f"其中 {c['p']:,} 个同向且两项原始 P < 0.05，两项均通过 BH 校正的有 {c['both_q']:,} 个。",
            f"{c['p']:,} agree with raw P < 0.05 in each. {c['both_q']:,} pass BH in both.",
        )
    elif not n:
        second = t(
            "两项分别进行多重检验校正。",
            "BH correction was performed separately within each model.",
        )
    elif key.startswith("opposite"):
        second = t(
            "估计方向不同并不能证明两项效应存在统计学差异。",
            "Different signs alone do not establish a difference between effects.",
        )
    else:
        second = t(
            f"其中两项主模型均通过 BH 校正的有 {c['both_q']:,} 个。",
            f"{c['both_q']:,} pass BH in both primary models.",
        )
    text = first + second
    findings = t(
        "GSE134809 受累区减未受累区 10 对，GSE266616 炎症区减邻近区 11 对。敏感性分析复用前一研究。",
        "GSE134809 involved − uninvolved, 10 pairs. GSE266616 inflamed − adjacent, 11 pairs. Sensitivity fits reuse GSE134809.",
    )
    stat = dict(
        **params,
        matches=n,
        both=c["both"],
        same=c["same"],
        opposite=c["opposite"],
        missing=c["missing"],
        both_p=c["both_p"],
        both_q=c["both_q"],
        same_p=c["p"],
        same_q=c["q"],
        scope_tested=base["both"],
        review=url,
        download=tab,
        source_url=info["models"]["atlas"]["source_url"],
        other_source_url=info["models"]["s362"]["source_url"],
    )
    rec = dict(
        kind="Paired ileal studies",
        url=url,
        title="GSE134809 · GSE266616",
        finding=findings,
        stats=stat,
    )
    extra = {"harmonize383": dict(**params, matches=n, label=label, preview=preview)}
    follow = (
        t("只看 GSE134809 过 BH 的 104 个呢？", "Only the 104 GSE134809 hits?")
        if s.scope == "all"
        else t("哪些基因方向相反？", "Which genes have opposite directions?")
    )
    if key.startswith("opposite"):
        follow = t("换成 CXCL13 呢？", "What about CXCL13?")
    out = mol.answer(
        a,
        q,
        h,
        ctx,
        "ileal study overlap",
        383,
        False,
        emit,
        text,
        [rec],
        follow=follow,
        extra=extra,
    )
    if online:
        from research68 import search

        out["literature"] = search("Crohn ileum paired single cell RNA GSE134809 GSE266616", 5)
        for i, r in enumerate(out["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return out


def install(a):
    old = a.run
    if getattr(old, "_studies383", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            s = scope.resolve(question, history)
            if s:
                return answer(a, question, history, s, online, emit)
        return old(question, online, emit, history, chart)

    run._studies383 = True
    a.run = run


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import harmonize383\nharmonize383.install(assistant65)\n" + at)


def build(out):
    old = D.parents[1] / "agent_consistency/public"
    cross = (old / "cross382.js").read_text()
    new = replace(
        cross,
        "same:'Same direction',opposite:",
        "same:'Same direction',both_p:'Both P < 0.05 · any direction',both_q:'Both BH q < 0.05 · any direction',opposite_q:'Opposite · both BH q < 0.05',opposite:",
    )
    (out / "cross382.js").write_text(new)
    sha = lambda s: sha256(s.encode()).hexdigest()[:12]
    (out / "study44.js").write_text(replace((old / "study44.js").read_text(), sha(cross), sha(new)))
    js = (D.parents[1] / "agent_compare/public/agent65.js").read_text()
    js = replace(js, "&&!d.cross379)return", "&&!d.cross379&&!d.harmonize383)return")
    js = replace(js, "'pieces368','cross379']", "'pieces368','cross379','harmonize383']")
    tag = "   if(d.cross379){"
    js = replace(
        js,
        tag,
        """   if(d.harmonize383){
      const r=d.harmonize383
      return {...fields,task:'ileum_gene_counts',mode:r.criterion,public_question:'GSE134809 · GSE266616 · '+r.scope+' · '+r.label,
       direction_rule:'Ileal resections, involved minus uninvolved | GSE266616, inflamed minus adjacent',
       test_basis:'Descriptive comparison, BH per model. Sensitivity fits reuse GSE134809.',
       full_table:new URL(d.records[0].stats.download,location.origin).href}
   }
"""
        + tag,
    )
    tag = "   if(info.task==='ileum_regions'||"
    js = replace(
        js,
        tag,
        """   if(info.task==='ileum_gene_counts'){
      const r=d.records[0]
      return [...lines,r.finding,d.harmonize383.preview,new URL(r.url,location.origin).href,info.full_table,r.stats.source_url,r.stats.other_source_url].filter(Boolean).join('\\n\\n')
   }
"""
        + tag,
    )
    tag = "     if(data.cross379&&data.records?.length){"
    js = replace(js, tag, (D / "links.js").read_text() + tag)
    (out / "agent65.js").write_text(js)
