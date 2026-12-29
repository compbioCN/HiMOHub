from pathlib import Path
from functools import wraps
from hashlib import sha256
from urllib.parse import urlencode
import re
from workflows356 import replace
import codetect388
from . import scope

D = Path(__file__).resolve().parent


def answer(a, q, h, s, online, emit):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))
    t = lambda z, en: z if zh else en
    d = codetect388.query(s.x, s.y, s.lineage)
    x, y = d["x"], d["y"]
    pop = t(scope.ZH[s.lineage], d["studies"][0]["label"])
    ctx = dict(
        genes=[x, y],
        diseases=["CD"],
        sites=["Ileum"],
        origin=s.origin,
        accessions=["GSE134809", "GSE266616"],
        zh=zh,
    )
    title = x + " + " + y + " · " + pop
    args = urlencode(dict(x=x, y=y, lineage=s.lineage))
    rec = []
    parts = []
    adjusted = []
    for m in d["studies"]:
        z = m["summary"]
        g = m["project"]
        n = z["complete"]
        side = (
            t("炎症区减邻近区", "Inflamed − adjacent")
            if m["id"] == 51
            else t("受累区减未受累区", "Involved − uninvolved")
        )

        def delta(v):
            return f"{v:+.3g}" + t(" 个百分点", " pp")

        if not n:
            if m["unmeasured"]:
                line = t("面板未测量 ", "Panel does not measure ") + ", ".join(m["unmeasured"])
            else:
                line = (
                    t("配对子集中没有该类细胞", "No cells of this type in this paired subset")
                    if z["status"] == "no_profiles"
                    else t("没有两侧均可测量的供者", "No complete pairs")
                )
            short = line
        else:
            how = t(
                f"{n}/{z['n_pairs']} 对可比较，{z['higher']} 人升高",
                f"{n}/{z['n_pairs']} complete pairs, {z['higher']} higher",
            )
            mean = delta(z["mean_delta_pp"])
            short = f"{mean} ({how})"
            line = short
            if z["p"] is not None:
                line += f" · P {z['p']:.3g} · Holm P {z['holm']:.3g}"
                adjusted.append((g, z["holm"]))
                if s.mode == "adjust":
                    short = f"Holm P {z['holm']:.3g} (n = {n})"
            else:
                line += t(" · 仅一对，不检验", " · single pair, no test")
            if s.mode == "leave":
                short = (
                    (
                        t("留一均值范围 ", "leave-one-pair-out range ")
                        + delta(z["omit_min_pp"])
                        + t(" 至 ", " to ")
                        + delta(z["omit_max_pp"])
                    )
                    if n > 1
                    else t("仅一对，无法留一", "single pair, cannot omit")
                )
            if s.mode == "depth":
                how = t(f"保留 {z['supported']}/{n} 对", f"{z['supported']}/{n} pairs retained")
                short = how + (" · " + delta(z["supported_delta_pp"]) if z["supported"] else "")
        parts.append(g + " " + short)
        path = "/study?id=" + str(m["id"]) + "&tab=genes#codetect388?" + args
        stats = dict(
            project=g,
            case=m["case"],
            reference=m["ref"],
            site=m["site"],
            lineage=s.lineage,
            x=x,
            y=y,
            holm_tests=d["holm_tests"],
            source_url=m["source_url"],
            missing=", ".join(m["unmeasured"]),
            audit="/api/codetect388/pairs.tsv?" + args,
            **z,
        )
        rec.append(
            dict(
                kind="Paired ileal co-detection",
                url=path,
                title=g + " · " + side,
                finding=line,
                stats=stats,
            )
        )
    message = title + t("，", " · ") + t("，", ". ").join(parts) + t("。", ". ")
    if s.mode == "depth":
        message += t(
            "两侧各需至少 20 个共同测量细胞及 10,000 个映射计数。",
            "Both regions require ≥20 jointly measured cells and ≥10,000 mapped counts.",
        )
    elif s.mode == "leave":
        message += t("每次只排除一对区域。", "Each omission removes one complete donor pair.")
    elif adjusted:
        hits = [g for g, v in adjusted if v < 0.05]
        if not hits:
            message += t(
                "可检验的结果均未通过 Holm 校正。", "No tested contrast passed Holm correction."
            )
        else:
            message += ", ".join(hits) + t(" 通过 Holm 校正。", " passed Holm correction.")
    follow = (
        t("去掉一个供者呢？", "What if we omit one donor?")
        if s.mode != "leave"
        else t("按测序深度筛选呢？", "What about the depth filter?")
    )
    info = dict(
        x=x,
        y=y,
        lineage=s.lineage,
        label=pop,
        mode=s.mode,
        holm_tests=d["holm_tests"],
        unit="percentage points",
        method=d["method"],
        pairs=rec[0]["stats"]["audit"],
        all_studies="/api/codetect388/summary.tsv?" + urlencode(dict(x=x, y=y)),
    )
    out = mol.answer(
        a,
        q,
        h,
        ctx,
        "paired RNA co-detection",
        391,
        False,
        emit,
        message,
        rec,
        follow=follow,
        extra={"joint391": info},
    )
    if online:
        from research68 import search

        out["literature"] = search("Crohn ileum single cell RNA " + x + " " + y, 5)
        for i, r in enumerate(out["literature"]["items"], 1):
            r["id"] = "W" + str(i)
    return out


def install(a):
    old = a.run
    if getattr(old, "_joint391", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if chart is None:
            s = scope.resolve(question, history)
            if s:
                return answer(a, question, history, s, online, emit)
        return old(question, online, emit, history, chart)

    run._joint391 = True
    a.run = run


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import ask391\nask391.install(assistant65)\n" + at)


def build(out):
    assets = D.parents[1]
    old = assets / "HiMOHub_step388/public"
    src = (old / "pair388.js").read_text()
    key = "     link(nav,'Donor pairs TSV ↓'"
    pair = replace(src, key, (D / "entry.js").read_text() + key)
    pair = replace(
        pair,
        "make(root,'style',css)",
        """make(root,'style',css+'\\nbody:has(#codetect388 .inline391) #dock37{display:none!important}')""",
    )
    (out / "pair388.js").write_text(pair)
    sha = lambda s: sha256(s.encode()).hexdigest()[:12]
    study = replace((old / "study44.js").read_text(), sha(src), sha(pair))
    (out / "study44.js").write_text(study)
    js = (assets / "HiMOHub_step386/public/agent65.js").read_text()
    js = replace(js, "&&!d.harmonize383)return", "&&!d.harmonize383&&!d.joint391)return")
    js = replace(js, "'cross379','harmonize383']", "'cross379','harmonize383','joint391']")
    js = replace(js, "|373|379|383)$/.test(d.version)", "|373|379|383|391)$/.test(d.version)")
    tag = "   if(d.harmonize383){"
    js = replace(
        js,
        tag,
        """   if(d.joint391){
      const r=d.joint391
      return {...fields,task:'ileal_codetection',mode:r.mode,
       public_question:r.x+' + '+r.y+' · '+r.label+' · '+r.mode,
       direction_rule:'Inflamed minus adjacent | Involved minus uninvolved · mean of donor differences in percentage points',
       test_basis:r.method.test+'. '+r.method.adjustment+' ('+r.holm_tests+' tests).',
       full_table:new URL(r.pairs,location.origin).href,
       summary_table:new URL(r.all_studies,location.origin).href}
   }
"""
        + tag,
    )
    tag = "   if(info.task==='ileum_gene_counts'){"
    js = replace(
        js,
        tag,
        """   if(info.task==='ileal_codetection'){
      lines.push(d.joint391.method.inclusion,info.full_table,info.summary_table)
      for(const r of d.records)lines.push([r.title,r.finding,new URL(r.url,location.origin).href,r.stats.source_url].join('\\n'))
      return lines.join('\\n\\n')
   }
"""
        + tag,
    )
    tag = "     if(data.harmonize383&&data.records?.length){"
    js = replace(
        js,
        tag,
        """     if(data.joint391&&data.records?.length){
       const v=data.joint391
       const nav=document.createElement('div')
       nav.dataset.joint391=''
       nav.style.cssText='display:flex;gap:.5rem 1rem;flex-wrap:wrap;line-height:1.55;margin:.5rem 0'
       for(const [href,title,download] of [[data.records[0].url,tr('Review donors','逐人核对')+' ↗'],[v.pairs,tr('Pairs','供者配对')+' TSV ↓',1],[v.all_studies,tr('Cell types','细胞类型')+' TSV ↓',1]]){
         const a=document.createElement('a')
         a.href=href
         if(download)a.download=''
         a.textContent=title
         nav.append(a)
       }
       details.before(nav)
     }
"""
        + tag,
    )
    (out / "agent65.js").write_text(js)
