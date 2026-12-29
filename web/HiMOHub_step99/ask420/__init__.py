"""Local within-donor and visit median questions for one explicitly named treatment sequence."""

import re
from functools import wraps
from statistics import median
import serial407

KEY = "m837_fd081e78d384"


def step(q, prev=None):
    if not isinstance(q, str) or not 0 < len(q) <= 290:
        return
    q = q.upper().strip()
    if re.search(
        r"重置|忘掉|换话题|重新开始|清空|显著|检验|剂量|疗效|安全|副作用|预后|应答|蛋白|空间|单细胞|其他|另一|结肠|皮肤|血|对照|安慰|停药|排除|不看|不要|无关|剔除|相关|均值|平均|差异基因|药效|文献|机制|12W|PBO|PLACEBO|SIGNIFIC|RESET|IGNORE|COLON|RESPONSE|MEAN|TREATMENT EFFECT|OTHER|PROTEIN|EXCLUDE|BLOOD|P.VALUE|[12]2周",
        q,
    ):
        return
    study = "GSE112366" in q
    if re.search(r"(?:GSE|GSM|GPL|SRP|CRA|PRJ|E-MTAB)\d+", q.replace("GSE112366", "")):
        return
    gene = re.findall(r"(?<![A-Z0-9-])(?:IL1B|GPR84)(?![A-Z0-9-])", q)
    if len(set(gene)) > 1:
        return
    arm = bool(re.search(r"UST[ -]?8W|每8周", q))
    fresh = study and arm and gene
    if not prev and not fresh:
        return
    if fresh:
        prev = None
    text = re.sub(r"GSE112366|IL1B|GPR84|UST[ -]?8W|每8周", " ", q)
    text = re.sub(r"([IM])-?W(?:K)?(44|8|0)\b", r" \2 ", text)
    words = set(re.findall("[A-Z]+", text))
    if words - set(
        "CD CROHN S DISEASE ILEUM ILEAL UST USTEKINUMAB WHY DO DOES DID IS WAS THE OF IN AND TWO THESE DIFFER DIFFERENT DIRECTION DIRECTIONS OPPOSITE SIGNS SIGN CHANGE CHANGES FROM TO ON BY VS WITH FOR BETWEEN AT INDUCTION MAINTENANCE WEEK WEEKS W WK M I DIFFERENCE DIFFERENCES MEDIAN MEDIANS VISIT VISITS DONOR DONORS SAME PERSON PEOPLE INDIVIDUAL WITHIN PAIRED PAIR PAIRS ALL MEASURED OBSERVED COMPLETE ONLY FULL FOLLOW UP BACK WHAT ABOUT HOW SWITCH USE INSTEAD COMPARE PLEASE SHOW ME BASELINE FINAL LAST ENDPOINT THROUGH EXPLAIN THIS THAT THEN IF WE CALCULATE THREE FILTER EXACTLY ARE VALUES DATA REVERSE FLIP REVERSED RECORDS".split()
    ):
        return
    nums = re.findall(r"\d+", text)
    if set(nums) - {"0", "8", "44", "3", "28", "35", "45", "40"}:
        return
    if re.search(
        r"44\s*周?\s*(?:到|至|→|TO)\s*(?:诱导)?第?(?:0|8)|(?:0|8)\s*周?\s*(?:减|−|-)\s*(?:维持)?第?44",
        text,
    ):
        return
    start = bool(re.search(r"基线|BASELINE|(?<!\d)0(?!\d)", text))
    middle = "8" in nums
    if start and middle:
        return
    if (
        (start or middle)
        and "44" not in nums
        and not re.search("末次|终点|FINAL|LAST|ENDPOINT", text)
    ):
        return
    if not prev and not (start or middle):
        return
    if (
        not re.search("变化|中位|配对|差值|方向|CHANGE|MEDIAN|PAIRED|DIFFER|同人|相反", text)
        and not prev
    ):
        return
    complete = bool(re.search("完整|齐全|都有|都测|COMPLETE|FULL FOLLOW|28|ALL THREE", text))
    all_ = bool(re.search("全部|所有人|所有记录|ALL DONORS|ALL MEASURED|ALL RECORDS", text))
    if complete and all_:
        return
    if (
        prev
        and not gene
        and not (
            complete
            or all_
            or start
            or middle
            or re.search("中位|为什么|方向|差值|WHY|MEDIAN|DIRECTION|EXPLAIN", text)
        )
    ):
        return
    return (
        gene[0] if gene else prev[0],
        0 if start else 8 if middle else prev[1],
        "complete" if complete else "all" if all_ or not prev else prev[2],
    )


def match(q, h):
    prev = None
    for turn in list(h or ())[-12:]:
        prev = step(turn.get("question"), prev) if isinstance(turn, dict) else None
    return step(q, prev)


def compute(gene, start, scope):
    code = "ust_ust8w_mw44_vs_iw" + str(start)
    z = serial407.query(dict(key=KEY, idx=837, gene=gene, code=code))
    (seq,) = z["sequences"]
    if seq["id"] != "ust8w" or z["gene"] != gene:
        raise ValueError
    x, y = z["second"], z["first"]
    rows = [
        (r["values"][x], r["values"][y]) for r in seq["rows"] if scope == "all" or r["complete"]
    ]
    pairs = [(a, b) for a, b in rows if None not in (a, b)]
    aa = [a for a, b in rows if a is not None]
    bb = [b for a, b in rows if b is not None]
    p = median(b - a for a, b in pairs)
    v = median(b for a, b in pairs) - median(a for a, b in pairs)
    m = median(bb) - median(aa)
    return dict(
        project="GSE112366",
        gene=gene,
        code=code,
        scope=scope,
        start=start,
        sequence="ust8w",
        n=len(rows),
        paired_n=len(pairs),
        earlier_n=len(aa),
        later_n=len(bb),
        paired_median=p,
        difference_of_paired_visit_medians=v,
        difference_of_visit_medians=m,
        summary_order_shift=v - p,
        coverage_shift=m - v,
        scale=z["scale"],
        source_url=z["source_url"],
        source_sha256=z["source_sha256"],
        url=f"/assay?idx=837&key={KEY}&mode=expression&gene={gene}#paired392?code={code}&open=visits&series=ust8w&cohort={scope}",
    )


def answer(a, q, h, s, emit):
    import molecule292

    gene, start, scope = s
    r = compute(*s)
    zh = bool(re.search("[一-龥]", q))
    t = lambda cn, en: cn if zh else en
    title = f"GSE112366 · Ust → Ust8W · {gene} · M-W44 − I-W{start}"
    n = r["paired_n"]
    u = r["earlier_n"]
    w = r["later_n"]
    p, v, m = [
        format(r[k], "+.6g")
        for k in (
            "paired_median",
            "difference_of_paired_visit_medians",
            "difference_of_visit_medians",
        )
    ]
    mode = (
        t("仅三次完整者", "All three visits measured")
        if scope == "complete"
        else t("全序列", "All donors")
    )
    msg = t(
        f"回肠表达，维持第44周减诱导第{start}周。{mode}中，{n} 人逐人相减再取中位数为 {p}。同一批人先取各次中位数再相减为 {v}。按两次各自实测的 {u} 和 {w} 人计算，中位数之差为 {m}。",
        f"Ileum, maintenance week 44 minus induction week {start}. {mode}. The median individual change in {n} pairs is {p}. Subtracting visit medians for the same people gives {v}. Using everyone measured at each visit ({u} then {w}) gives {m}. ",
    )
    if r["paired_median"] * r["difference_of_paired_visit_medians"] < 0:
        msg += t(
            "固定同一批人后，改变汇总顺序就已反向。",
            "Changing summary order alone reverses the sign within the same people.",
        )
    else:
        msg += t("前两项只改变汇总顺序。", "The first two differ in summary order.")
    msg += (
        t("第三项另改变了纳入人群。", " The third also changes the measured group.")
        if u != n or w != n
        else t("三项使用同一批人。", " All three use the same donors.")
    )
    meta = dict(
        genes=[gene],
        diseases=["CD"],
        sites=["ileum"],
        accessions=["GSE112366"],
        zh=zh,
        origin=0 if step(q) else len(h),
    )
    rec = dict(
        kind="Paired changes", title=title, url=r["url"], stats=r, finding=msg + " " + r["scale"]
    )
    follow = (
        t("只看三次完整者呢？", "Only complete records?")
        if scope == "all"
        else t("换回全部记录呢？", "All records?")
    )
    return molecule292.answer(
        a,
        q,
        h,
        meta,
        "paired median change",
        420,
        False,
        emit,
        title + " · " + msg,
        [rec],
        follow=follow,
        extra={"visits420": r},
    )


def install(a):
    old = a.run
    if getattr(old, "_visits420", False):
        return

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        s = match(question, history) if chart is None and not online else None
        if s:
            return answer(a, question, history, s, emit)
        return old(question, online, emit, history, chart)

    run._visits420 = True
    a.run = run


def server_patch(src, once):
    tag = "import excess414\nexcess414.install(assistant65)"
    return once(src, tag, tag + "\nimport ask420\nask420.install(assistant65)")


def build(out, *, assets=None):
    return {}
