"""Compare nested measurement scopes in existing GSE179285 biopsy tables."""

from pathlib import Path
from functools import wraps
import re
import colon310 as c
from . import routing as route
from .pairs import lookup

D = Path(__file__).resolve().parent


def offer(d):
    if (
        not isinstance(d, dict)
        or not d.get("colon310")
        or d.get("version") not in ("HiMOAgent 303", "HiMOAgent 310")
    ):
        return d
    scope = d["colon310"]
    if (
        scope.get("batches") in ("all", "shared")
        and scope.get("region")
        and d.get("records")
        and not d["result"].get("follow")
    ):
        d["result"]["follow"] = route.PRESETS[int(bool(d["scope"]["zh"]))]
    return d


def num(z):
    if z and float(f"{z:.4g}") == 0.05 and z != 0.05:
        return f"{z:.8g}"
    return f"{z:.4g}"


def signed(z):
    return ("+" if z > 0 else "") + num(z)


def fmt_interval(row):
    return f"95% CI {num(row['lo'])} – {num(row['hi'])}"


def compare(a, q, h, s, online, emit, chart):
    zh = bool(re.search("[一-龥]", q))

    def t(cn, en):
        return cn if zh else en

    dx = s["dx"]
    g = s["gene"]
    site = s["organ"].capitalize()
    pairs = (
        lookup(g, dx, s["organ"], region=s["region"], status=s["status"], reverse=s["reverse"])
        if not (s.get("error") or s.get("studies"))
        else []
    )
    if not pairs:
        return c.reply(a, q, h, s, online, emit, chart)
    ctx = dict(
        genes=[g],
        diseases=[dx],
        sites=[site],
        accessions=[c.PROJECT],
        zh=zh,
        origin=0 if s.get("fresh") else len(h),
    )
    region = c.region(pairs[0][0], zh)
    chunks = [f"{c.PROJECT} · {g} · {region}" + t("。", ".")]
    metric = s.get("metric", "q")
    cut = s.get("cut", 0.05)
    records = []
    for full, shared in pairs:
        for row in (full, shared):
            row.update(metric=metric, threshold=cut, passed=row[metric] < cut)
            row["url"] = row["url"].split("&color72=")[0] + f"&color72={metric}&cut72={cut:g}"
        i = 2 if full["reverse"] else 1
        n, m = (r[f"n{i}"] for r in (full, shared))
        b = full[f"n{3 - i}"]
        state = full["status"]
        cncase = c.ZH[state] + "的" + dx + "活检"
        encase = state + " " + dx + " biopsies"
        first, second = ("未发炎对照", cncase) if full["reverse"] else (cncase, "未发炎对照")
        one, two = (
            ("uninflamed controls", encase) if full["reverse"] else (encase, "uninflamed controls")
        )
        x, y = full["effect"], shared["effect"]
        if x * y > 0:
            dcn, den = ("高", "higher") if x > 0 else ("低", "lower")
            cn = f"{first}的表达估计值在两种范围内均{dcn}于{second}"
            en = f"Expression estimates were {den} in {one} than in {two} in both comparisons"
        elif x * y < 0:
            cn = f"{first}与{second}相比，效应方向发生变化"
            en = f"The direction changed for {one} vs {two}"
        else:
            cn = f"{first}与{second}相比，至少一项估计为零"
            en = f"At least one estimate was zero for {one} vs {two}"
        left, right = full["passed"], shared["passed"]
        mark = {
            (True, True): t("都达到", "both met"),
            (False, False): t("均未达到", "neither met"),
            (True, False): t("仅全部批次达到", "only the full comparison met"),
            (False, True): t("仅共同批次达到", "only the restricted comparison met"),
        }[left, right]
        text = f"Δ {signed(x)} → {signed(y)}"
        qtext = f"BH q {num(full['q'])} → {num(shared['q'])}"
        if metric == "p":
            chunks.append(
                t(
                    f"{qtext}，两项中有 {sum(r['q'] < cut for r in (full, shared))} 项通过 BH 校正。",
                    f"{qtext}. {sum(r['q'] < cut for r in (full, shared))} of 2 met BH q < {cut:g}.",
                )
            )
            qtext = t("原始 P", "Raw P") + f" {num(full['p'])} → {num(shared['p'])}"
        chunks.append(
            t(
                f"{cn}（{text}）。共同批次保留病例测量 {m}/{n} 份、对照 {b}/{b} 份。{qtext}，{mark} {cut:g} 阈值。",
                f"{en} ({text}). Shared batches retained {m}/{n} case and {b}/{b} control measurements. {qtext}, {mark} the {cut:g} cutoff.",
            )
        )
        if full["ci_includes_zero"] != shared["ci_includes_zero"]:
            chunks.append(
                t("限定后 95% 区间包含零。", "After restriction the 95% CI includes zero.")
                if shared["ci_includes_zero"]
                else t("限定后 95% 区间不再包含零。", "After restriction the 95% CI excludes zero.")
            )
        for row in (full, shared):
            scope = c.batch(row, zh)
            desc = f"{row['case']} vs {row['ref']} · {row['n1']} vs {row['n2']} measurements · Δ {signed(row['effect'])} · {fmt_interval(row)} · P = {num(row['p'])} · BH q = {num(row['q'])} · {row['bh_tests']:,} tests"
            records.append(
                dict(
                    kind="Microarray",
                    title=f"{g} · {region} · {scope}",
                    finding=desc,
                    stats=row,
                    url=row["url"],
                )
            )
    if len(pairs) == 2:
        chunks.append(
            t(
                "两种炎症状态共用对照，未直接相互比较。",
                "Both case states reuse the same controls and were not directly compared.",
            )
        )
    if re.search(
        r"配对|供者|独立|人数|患者|多少人|people|patients?|donors?|matched|independent|paired",
        q,
        re.I,
    ):
        chunks.append(
            t("缺少供者编号，不能判断供者配对。", "Donor identifiers are unavailable for pairing.")
        )
    chunks.append(
        t(
            "两次比较复用对照，不能视为独立验证。未直接检验效应差异，也无法归因于批次。",
            "The comparisons reuse the same controls. They cannot establish independent replication, a difference in effects or a batch effect.",
        )
    )
    selection = dict(c.scope(s), batches="both", metric=metric, threshold=cut)
    extra = dict(
        paired316=dict(**selection, pairs=len(pairs)),
        transcript300=dict(
            disease=dx, site=site, control="healthy", only=[c.PROJECT], kind="array"
        ),
    )
    if chart:
        extra["chart"] = chart
    d = c.t3.mol.answer(
        a,
        q,
        h,
        ctx,
        "batch sensitivity",
        316,
        False,
        emit,
        t("", " ").join(chunks),
        records,
        extra=extra,
    )
    if online:
        from research68 import search

        d["literature"] = search(
            " ".join([g, a.dx[dx]["label"], pairs[0][0]["segment"], "transcriptomics", c.PROJECT]),
            5,
        )
        for j, item in enumerate(d["literature"]["items"], 1):
            item["id"] = "W" + str(j)
    return d


def install(a, reg):
    if getattr(a, "_paired316", False):
        return
    old = a.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        def fallback():
            return offer(old(question, online, emit, history, chart))

        if not isinstance(question, str) or len(question) > 220:
            return fallback()
        if re.match(r"(?i)^explain\b|^解读这张图|^解释这个结果", question.strip()):
            return fallback()
        anchor = None
        if chart is not None:
            anchor = c.source(chart, reg)
            if not anchor:
                return fallback()
        derived = route.resolve(a, question, history, anchor)
        if not derived:
            return fallback()
        if anchor:
            proof = c.focus303.answer(reg, "Explain this view.", chart, history)
            if not c.verified(proof, anchor):
                return fallback()
        mode, s = derived
        if mode == "pair":
            return compare(a, question, history, s, online, emit, chart)
        return offer(c.reply(a, question, history, s, online, emit, chart))

    a.run = run
    a._paired316 = True


def agent(js):
    version = "'HiMOAgent 310'].includes(data.version) && data.transcript300"
    target = "'HiMOAgent 310','HiMOAgent 316'].includes(data.version) && data.transcript300"
    mark = "         for(const r of rows){\n           const v=r.stats,item=document.createElement("
    dedup = "if(d.source199?.kind!=='summary'&&key&&"
    if target in js and "list.dataset.paired316" in js:
        return js
    if any(js.count(k) != 1 for k in (version, mark, dedup)):
        raise ValueError("Check the current S310 renderer before adding the paired comparison.")
    return (
        js.replace(version, target)
        .replace(mark, (D / "table316.js").read_text() + mark)
        .replace(dedup, "if(!d.colon310&&d.source199?.kind!=='summary'&&key&&")
    )


def build(out, src):
    (Path(out) / "agent65.js").write_text(agent(Path(src).read_text()))
