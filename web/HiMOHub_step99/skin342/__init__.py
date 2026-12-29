"""Publish cell-specific contrasts without pooling studies or nested phenotypes."""

from functools import wraps
from pathlib import Path
import re
from . import route
import studies342

D = Path(__file__).resolve().parent
NAMES = {
    "T": "T 细胞",
    "DC": "树突状细胞",
    "Fibroblast": "成纤维细胞",
    "PI16": "PI16⁺ 外膜样成纤维细胞",
}
MESSAGES = {
    "scope": (
        "该研究或细胞群不属于所选疾病的皮肤供者比较。",
        "This study or cell population does not match the skin donor comparison.",
    ),
    "order": (
        "暂不支持该筛选或反向比较，请查看原模型的比较方向和 P、BH q。",
        "This filter or reverse comparison is unavailable. Check the original contrast and its P and BH q values.",
    ),
    "gene": (
        "想查看哪个基因？请输入单个基因符号。",
        "Which gene should I look up? Enter a single symbol.",
    ),
    "one": ("请一次查询一个基因。", "Please select one gene at a time."),
    "unknown": (
        "供者模型索引中没有这个基因符号。",
        "The donor models have no matching gene symbol.",
    ),
}


def summary(tr, sub, name):
    tested = [r for r in sub if r["status"] == "tested"]
    n = len(tested)
    if not n:
        return tr(
            f"{name}缺少该基因的检验，无法判断差异。",
            f"No test was available for {name.lower()}. The direction is unknown.",
        )
    up = sum(r["effect"] > 0 for r in tested)
    down = sum(r["effect"] < 0 for r in tested)
    sign = (
        tr("较高", "higher")
        if up == n
        else tr("较低", "lower")
        if down == n
        else tr("无变化", "unchanged")
        if up + down == 0
        else None
    )
    if n == 2:
        phrase = (
            tr(f"两项研究的估计值均{sign}", f"both estimates were {sign}")
            if sign
            else tr("两项研究的方向不一致", "the estimates differed in direction")
        )
    else:
        proj = tested[0]["project"]
        phrase = (
            tr(f"{proj} 的估计值{sign}", f"the estimate in {proj} was {sign}")
            if len(sub) == 1
            else tr(
                f"仅 {proj} 有检验，估计值{sign}",
                f"only {proj} reported a test and the estimate was {sign}",
            )
        )
    k = sum(r["q"] < 0.05 for r in tested)
    return tr(
        f"{name}中，{phrase}，{k}/{n} 项达到 BH q < 0.05。",
        f"For {name}, {phrase}. {k} of {n} met BH q < 0.05.",
    )


def reply(a, q, h, s, online, emit):
    import molecule292 as mol

    zh = bool(re.search("[一-鿿]", q))

    def tr(c, e):
        return c if zh else e

    pso = s.dx == "PsO"
    contrast = (
        tr(
            "银屑病基线皮损与同一供者非皮损皮肤",
            "Psoriasis at baseline, lesional versus nonlesional skin from the same donor",
        )
        if pso
        else tr("系统性硬化症皮肤与健康皮肤", "Systemic sclerosis skin versus healthy skin")
    )
    ctx = dict(
        genes=[s.gene] if s.gene else [],
        diseases=[s.dx],
        sites=["Skin"],
        accessions=[s.project] if s.project else [],
        zh=zh,
        origin=s.origin,
    )
    if s.reason:
        msg = (
            tr(*MESSAGES[s.reason])
            if s.reason != "control"
            else tr(
                f"这里可核对{contrast}。没有符合指定对照或时间点的供者比较。",
                f"The requested control or time point is unavailable here. The comparison covers {contrast}.",
            )
        )
        return mol.answer(
            a,
            q,
            h,
            ctx,
            "cell-specific donor contrasts",
            342,
            False,
            emit,
            msg,
            [],
            extra=dict(skin342={"needs": s.reason}),
        )
    table = studies342.query(s.dx, s.gene, s.cell)
    rows = [r for r in table["rows"] if not s.project or r["project"] == s.project]
    ctx["accessions"] = list(dict.fromkeys(r["project"] for r in rows))
    parts = [s.gene + " · " + contrast + tr("。", ".")]
    records = []
    for group in dict.fromkeys(r["cell"] for r in rows):
        sub = [r for r in rows if r["cell"] == group]
        name = tr(NAMES[group], sub[0]["population"])
        parts.append(summary(tr, sub, name))
        for r in sub:
            label = r["project"] + " · " + name
            unit = (
                tr(f"{r['donors']} 对", f"{r['donors']} pairs")
                if r["paired"]
                else f"{r['n1']} vs {r['n2']}"
            )
            desc = tr("未检验", "Not tested")
            if r["status"] == "tested":
                desc = f"log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {r['p']:.4g} · BH q {r['q']:.4g}"
            records.append(
                dict(
                    title=label,
                    kind="Donor pseudobulk",
                    url=r["url"],
                    finding=tr("模型供者", "Model donors") + " " + unit + " · " + desc,
                    stats=r,
                )
            )

    if not s.cell:
        parts.append(
            tr(
                "两类细胞可来自同一供者，人数不相加。",
                "The two populations can share donors. Their counts cannot be added.",
            )
            if pso
            else tr(
                "PI16⁺ 外膜样细胞属于成纤维细胞亚群，两层结果有重叠。",
                "PI16⁺ adventitial-like fibroblasts are a subset of fibroblasts. The two analyses overlap.",
            )
        )
    if re.search(r"独立|合并|重叠|重复|independent|overlap|pooled|combine", q, re.I):
        parts.append(
            tr(
                "来源登记不能排除重复供者，不合并人数或效应。",
                "Registry records cannot rule out donor overlap. Counts and effects are kept separate.",
            )
        )
    if re.search(r"人数|多少人|样本量|几位|多少对|how many|sample size", q, re.I):
        counts = {
            r["project"]: (
                str(r["donors"]) + tr(" 对", " pairs") if r["paired"] else f"{r['n1']} vs {r['n2']}"
            )
            for r in rows
        }
        parts.insert(
            1,
            tr("模型供者为 ", "Model sizes in donors are ")
            + ", ".join(f"{k} {v}" for k, v in counts.items())
            + tr("。", "."),
        )
    if len(ctx["accessions"]) > 1:
        parts.append(
            tr(
                "取材方式不同，按研究分别报告。",
                "Sampling protocols differ. Estimates are shown separately.",
            )
            if pso
            else tr(
                "模型未校正批次，用药状态未确定。",
                "Models lack batch adjustment. Treatment status is unknown.",
            )
        )
    extra = dict(skin342=dict(cell=s.cell, disease=s.dx, gene=s.gene, study=s.project))
    follow = (
        tr("两类细胞都看", "Show both cell types")
        if s.cell
        else tr("只看树突状细胞", "Only dendritic cells")
        if pso
        else tr("只看 PI16⁺ 外膜样成纤维细胞", "Only PI16+ fibroblasts")
    )
    d = mol.answer(
        a,
        q,
        h,
        ctx,
        "cell-specific donor contrasts",
        342,
        False,
        emit,
        tr("", " ").join(parts),
        records,
        follow=follow,
        extra=extra,
    )
    if online and any(r["status"] == "tested" for r in rows):
        from research68 import search

        terms = [
            "psoriasis" if pso else "systemic sclerosis",
            s.gene,
            "skin single cell",
            *ctx["accessions"],
        ]
        d["literature"] = search(" ".join(terms), 5)
        for j, item in enumerate(d["literature"]["items"], 1):
            item["id"] = "W" + str(j)
    return d


def install(a):
    if getattr(a, "_skin342", False):
        return
    route.configure(a.dx)
    original = a.run

    @wraps(original)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(history, (list, tuple))
            and isinstance(question, str)
            and 0 < len(question) <= 250
        ):
            if not route.possible(question, history):
                return original(question, online, emit, history, chart)
            s = route.resolve(question, history)
            if s:
                return reply(a, question, history, s, online, emit)
        return original(question, online, emit, history, chart)

    a.run = run
    a._skin342 = True


def server_patch(src, once):
    at = "import latency190\nlatency190.install(assistant65)"
    return once(src, at, "import skin342\nskin342.install(assistant65)\n" + at)


def build(out):
    source = (D.parents[1] / "HiMOHub_step340/public/agent65.js").read_text()
    anchor = "     if((data.space336 || data.space340)"
    assert source.count(anchor) == 1
    (out / "agent65.js").write_text(source.replace(anchor, (D / "table.js").read_text() + anchor))
