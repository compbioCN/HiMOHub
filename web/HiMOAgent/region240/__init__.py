"""Reconstruct a public section and a rectangular selection for HiMOAgent."""

from datetime import datetime, timezone
from functools import wraps
from pathlib import Path
from urllib.parse import urlencode
import re, subprocess

D = Path(__file__).resolve().parent
GENE = r"[a-zA-Z][a-zA-Z0-9_.-]{0,59}"
SYMBOL = re.compile(GENE)
SWITCH = re.compile(
    r"(?i)^(?:(?:请|那|再|只|看看|看|换成|换|改成|改为|比较|基因|切换到|查|试试|这个区域的|同一区域的|在同一区域|这个选区的|同一选区的|选区里|呢|的|\b(?:same region|in this region|in the same region|gene|how about|what about|switch to|use|try|and|compare|show me)\b|[ ,，])+)?("
    + GENE
    + r")(?:[ ,，]*(?:呢|怎么样|如何|在这里呢|in the same region|in this region|here))?$"
)


def parse(q):
    text = q.strip().rstrip("。!?？.！").strip()
    if not text or len(text) > 140:
        return
    text = re.sub(r"^(请问|请帮我|请告诉我|请你|请)(这个|这张)?", lambda m: m[2] or "", text)
    if re.fullmatch(
        r"(?i)(?:explain (?:this|the) (?:view|map|region|plot|selection)|summari[sz]e (?:this|the) (?:region|selection)|compare (?:this|the) region (?:with|to) (?:the )?rest(?: of (?:the )?section)?|(?:请|帮我|再|重新)*(?:解释|解读|总结|分析|比较)(?:一下)?(?:这个|本|当前|选中|这一|这张|框内|图中|该|原来|原|选定|的|与|和|其余|其他|剩余|位置|框外|选区|切片|区域|图像|图|结果|差别|差异|表达|水平)+|选区与其余位置有何差异|框内和框外有什么区别|这张图说明什么|这个选区有什么特点|这里的表达更高吗|选区内外差异如何|how does this region compare to the rest of the section|what does this (?:view|map|region|plot) show)",
        text,
    ):
        return "compare", None
    if re.fullmatch(
        r"(?i)(?:how many (?:positions|spots) (?:have|show) (?:detectable )?expression|(?:compare |what are the |what is the )?detection rates?|(?:请|比较|多少|有|的|和|其余|位置|检出|率|检测|选区|区域|基因|表达|点位|框内|框外|多少个|是多少|了|这个|就是|各|分别|阳性|差异|情况|呢|请问|如何)+)",
        text,
    ) and re.search(r"检出|检测|阳性|多少|detection|positions|spots", text, re.I):
        return "detected", None
    if re.fullmatch(
        r"(?i)(?:is (?:this|it|the difference) (?:statistically )?significant|is there a (?:statistically )?significant difference|p[ -]?value|how many (?:independent )?donors(?: are there)?|(?:有|多少|个|供者|人|独立|样本|吗|这个|差异|显著|的|选区|统计学|意义|p值|能|算|可以|检验|这张|切片|位置|性|是否|呢|几个|是|选中|结果|检出率|表达|这里|看|出|数量|具有|属于|具备|有无|能否|给出|如何|为)+)",
        text,
    ) and re.search(r"供者|样本|显著|统计|p值|significant|value|donors", text, re.I):
        return "inference", None
    if re.fullmatch(
        r"(?i)(?:选区里|这里|这块|图中|这张切片|该切片|这个区域|框内|框内外|这里面|目前|选区内外|这|这个选区)?(?:可以|能|一共|共|有|包含|来自|包括|有无|算|求|多少|几|独立|个|名|位|的|不同)*(?:供者|供体|病人|人|患者|患者样本|生物学重复|样本|p ?值|显著性)(?:吗|呢|有几个|有几位|有多少|是多少|可以算吗|能算吗|多大)?|(?:can (?:you|we) (?:calculate|get) (?:a |the )?p[ -]?value|how many (?:independent )?(?:donors|people|patients|samples)(?: are represented| are there| are included)?(?: in (?:this|the) (?:selection|region|section))?)",
        text,
    ):
        return "inference", None
    if re.fullmatch(
        r"(?i)(?:(?:这张图|这个区域|选区|框内|框外|区域内|选中区域|剩余部分)(?:和|与|对比|跟)?){1,2}(?:相比|比起来)?(?:怎么样|有什么不同|有什么差异|有什么差别|有什么区别|有什么变化|表达有什么区别|相差多少|差多少|哪个更高|有多大差异|表达量是多少)|how (?:does|do) (?:this region|the selected region|these spots) compare (?:to|with) (?:the )?(?:other spots|other positions|rest(?: of the section)?)",
        text,
    ):
        return "compare", None
    m = SWITCH.fullmatch(text)
    if m and (m[1].isupper() or re.search("[0-9]", m[1]) or m[1] != text):
        gene = m[1].upper()
        if gene not in {
            "ME",
            "HELP",
            "T",
            "B",
            "A",
            "YES",
            "NO",
            "HERE",
            "THE",
            "NEXT",
            "MORE",
            "STOP",
            "CANCEL",
            "TREATMENT",
            "SOURCE",
            "GUT",
            "IS",
            "SEE",
            "SAME",
            "CELL",
            "CELLS",
            "WHERE",
            "WHAT",
            "WHEN",
            "COUNTS",
            "COMPARE",
            "COMPARISON",
            "DATASET",
            "THIS",
            "THAT",
            "IT",
            "WHY",
            "YES",
            "NO",
            "GO",
            "THANKS",
            "OK",
            "RNA",
            "DNA",
            "GSE",
            "DATA",
            "SPOTS",
            "DETECTION",
        } and not re.match(r"^(GSE|GSM|GPL)[0-9]+$", gene):
            return "gene", gene


def context(sp, chart):
    if set(chart) != {"kind", "id", "gene", "box"} or not all(
        type(x) is str and 0 < len(x) < 200 for x in chart.values()
    ):
        raise ValueError("Invalid section view.")
    if not SYMBOL.fullmatch(chart["gene"]) or not re.fullmatch("[0-9eE.,+-]+", chart["box"]):
        raise ValueError("Invalid map.")
    p, m = sp.get_id(chart)
    sp.lookup(m["id"], chart["gene"])
    return m


def reply(sp, q, history, v):
    import area234

    m = context(sp, v)
    task = parse(q)
    if not task:
        return
    action, nextgene = task
    zh = bool(re.search("[一-鿿]", q))
    gene = nextgene or v["gene"]
    missing = False
    try:
        sp.lookup(m["id"], gene)
    except ValueError:
        missing = True
        gene = v["gene"]
    summary = area234.summary(sp, dict(v, layer="gene", gene=gene))
    k = summary["id"]
    g = summary["title"]
    current = dict(v, gene=g)
    url = "/spatial?" + urlencode(dict(id=k, view="expression", gene=g, box=v["box"]))
    title = f"{k} · {g}"
    n, o = summary["inside"], summary["outside"]
    a, b = summary["region"], summary["rest"]
    diff = summary["difference"]
    dx = a["nonzero_pct"] - b["nonzero_pct"]

    def pct(x, count):
        return f"{x['nonzero']:,}/{count:,} ({x['nonzero_pct']:.4g}%)"

    percent = pct(a, n) + " vs " + pct(b, o)

    def signed(x):
        return f"{x:+.4g}" if x else "0"

    def pct_zh(x, count):
        return f"{x['nonzero']:,}/{count:,}（{x['nonzero_pct']:.4g}%）"

    if zh:
        contrast = "相同" if diff == 0 else "更高" if diff > 0 else "更低"
        answer = (
            f"{k} 中，选区与其余位置的 {g} 平均表达相同。"
            if not diff
            else f"{k} 中，选区的 {g} 平均表达比同切片其余位置{contrast}。"
        )
        answer += f"框内 {n:,} 个位置的均值为 {a['mean']:.4g}，框外 {o:,} 个位置为 {b['mean']:.4g}，差值为 {signed(diff)}。"
        detected = f"{g} 在框内检出 {pct_zh(a, n)}，框外检出 {pct_zh(b, o)}。" + (
            f"检出率相差 {abs(dx):.4g} 个百分点。" if dx else "两处检出率相同。"
        )
        inference = "两组位置来自同一张切片，不能据此推算独立供者数或给出供者间差异的 P 值。"
        tip = "在相同选区输入另一个基因名，或打开选区下载汇总表。"
        method = "均值包含零值，表达量按每万计数归一化后取 log1p。"
        unavailable = f"该切片未收录 {nextgene}。当前选区仍显示 {g}。"
    else:
        direction = "higher" if diff > 0 else "lower"
        answer = (
            (
                f"Mean {g} expression was {direction} in the region than in the rest of {k}"
                if diff
                else f"Mean {g} expression was equal inside and outside the region on {k}"
            )
            + f". Means were {a['mean']:.4g} and {b['mean']:.4g} across {n:,} and {o:,} positions (Δ {signed(diff)})."
        )
        detected = f"{g} was detected at {percent} of positions inside vs outside the region ({signed(dx)} percentage points)."
        inference = "These positions come from a single section. They cannot establish the number of independent donors or support a between-donor P value."
        method = "Means include zeros on the log1p counts per 10,000 scale."
        tip = "Enter another gene for the same region or open the map to download the summary."
        unavailable = f"{nextgene} is unavailable on this section. The selection still shows {g}."
    brief = detected if action == "detected" else inference if action == "inference" else answer
    finding = (
        ((answer + " ") if action in ("detected", "inference") else "")
        + method
        + (" " + detected if action != "detected" else "")
    )
    if missing:
        brief = unavailable
    records = (
        []
        if missing
        else [
            dict(id="V1", title=title, kind="Spatial RNA", url=url, finding=finding, stats=summary)
        ]
    )
    return dict(
        version="HiMOAgent 240",
        date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        scope=dict(zh=zh, genes=[g], diseases=[], programs=[], populations=[]),
        records=records,
        chart=current,
        view71=dict(url=url, label=title),
        memory=dict(topic=title, available=len(history), intent="chart", reset=True),
        trace=[dict(role="Public section", status="ok", count=len(records))],
        literature=dict(status="off", items=[]),
        result=dict(
            mode="records" if records else "no_match",
            answer=brief,
            next=tip,
            evidence=[dict(id="V1", label=title, text=finding, url=url)] if records else [],
            ids=["V1"] if records else [],
        ),
    )


def install(agent):
    import spatial_service30 as sp

    old = agent.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict) and chart.get("kind") == "region":
            result = reply(sp, question, history, chart)
            if result:
                return result
            chart = None
        return old(question, online, emit, history, chart)

    agent.run = run


def server_patch(src, once):
    src = once(
        src,
        'web71.frame("/study" if path=="/assay" else path,',
        'web71.frame("/study" if path in ("/assay","/spatial") else path,',
    )
    key = "import latency190\nlatency190.install(assistant65)"
    return once(src, key, "import region240\nregion240.install(assistant65)\n" + key)


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    def make(name, pairs):
        src = Path((assets or {}).get(name, D / "inputs" / name)).read_text()
        for a, b in pairs:
            if src.count(a) != 1:
                raise ValueError(a)
            src = src.replace(a, b)
        subprocess.run(["node", "--check"], input=src, text=True, check=True)
        (out / name).write_text(src)

    make(
        "chat66.js",
        [
            ("const fields82={", "const fields82={\n   region:'id box gene',"),
            (
                "if(!['gene','tissue'].includes(base.kind)",
                "if(!['gene','tissue','region'].includes(base.kind)",
            ),
        ],
    )
    make(
        "view71.js",
        [
            ("const titleFor={", "const titleFor={region:'Spatial RNA region',"),
            (
                "const prompt={",
                "const prompt={region:'How many positions have detectable expression?',",
            ),
            (
                "second.textContent=state.view.kind==='tissue'",
                "second.textContent=state.view.kind==='region'?'Detection rates':state.view.kind==='tissue'",
            ),
        ],
    )
    key = "     if(opt.box&&opt.layer!=='pair'&&r.region&&r.region<r.n)summary234(el,p,r)"
    make(
        "spatial30.js",
        [
            ("+x<=1e-300?'<1e−300'", "x>0&&+x<=1e-300?'<1e−300'"),
            (" async function show(){", " async function show(){\n   window.View71?.clear()"),
            (" async function map(opt){", " async function map(opt){\n   window.View71?.clear()"),
            (
                key,
                key
                + """
     if(opt.box&&opt.layer==='gene'&&r.region&&r.region<r.n&&r.gene&&/^[a-zA-Z][a-zA-Z0-9._-]{0,59}$/.test(r.gene)){
       const view240={kind:'region',id,box:r.area227.join(','),gene:r.gene}
       const holder=$('area234')
       window.View71?.set(holder,view240,id+' · '+r.gene+' · '+fmt(r.region)+' '+m.unit,()=>serial===s&&holder.isConnected)
     }""",
            ),
        ],
    )
