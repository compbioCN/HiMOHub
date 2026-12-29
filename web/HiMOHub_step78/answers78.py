"""Two measured features in the same profile, with the population defined by the study view."""

import re
from urllib.parse import urlencode
from fractions import Fraction
from atlas73 import CLINIC, blocked, TITLES, ZH
import answers73, answers77, engine78


def rx(s):
    return re.compile(s, re.I)


JOINT = rx(
    r"共(?:表达|测|同|检出)|双阳|两[个者].*检出|一起表达|同时|相关|co[- ]?(?:express|detect|positiv)|double[- ]positiv|joint|together|correlat|both genes|overlap|pearson"
)
SPLIT = rx(
    r"分别|单独|各自|各有|单阳|都没|阴性|各多少|四种|only|either|neither|alone|breakdown|split|partition"
)
CONTEXT = rx(
    r"两个|这对|这[里张个些]|多少|显著|解释|检出|阳性|比例|分母|覆盖|结论|共现|什么|图中|如何|多少|表达|测量|为什么|explain|this view|how many|measured|expressed|positive|significant|count|fraction|percentage|denominator|both"
)
CORR = rx(r"相关|pearson|correlat")
STATS = rx(r"显著|p[ -]?值|significan|p[ -]?value")


def as_pair(a, q, view):
    if (
        not JOINT.search(q)
        or set(view) != {"kind", "id", "level", "index", "gene", "program"}
        or view["program"]
        or not view["gene"]
    ):
        return
    i, k, j = a.select(dict(kind="map", id=view["id"], level=view["level"], index=view["index"]))
    genes = answers77.requested_features(a, q, a.data[i][k][j][0] if j is not None else "")
    first = view["gene"].upper()
    if len(genes) == 1 and first not in genes:
        genes.insert(0, first)
    if len(genes) != 2 or first not in genes:
        return
    return dict(kind="pair", id=str(i), level=k, index=view["index"], x=genes[0], y=genes[1])


def answer(a, q, v, history):
    if set(v) != {"kind", "id", "level", "index", "x", "y"} or any(
        type(value) != str for value in v.values()
    ):
        raise ValueError
    i, k, j = a.select(dict(kind="map", id=v["id"], level=v["level"], index=v["index"]))
    selection = {key: v[key] for key in ("x", "y", "level", "id")}
    data = engine78.resolve(selection)
    if blocked(q) or CLINIC.search(q) or answers73.UNRELATED.search(q):
        return
    project = data["project"]
    if any(
        c.upper() not in project.upper().split("/")
        for c in re.findall(r"(?:GSE|CRA|PRJNA|E-MTAB-)[0-9]+", q, re.I)
    ):
        return
    prompt = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I)
    if a.agent.route(prompt)["diseases"]:
        return
    zh = bool(re.search("[一-鿿]", prompt))

    def t(z, en):
        return z if zh else en

    focus = data["rows"][j] if j is not None else data
    x, y = data["x"], data["y"]
    genes = answers77.requested_features(a, prompt, focus.get("label", ""))
    if set(genes) - {x, y}:
        return
    rank = answers77.RANK.search(prompt)
    if not (
        JOINT.search(prompt)
        or SPLIT.search(prompt)
        or CONTEXT.search(prompt)
        or rank
        or STATS.search(prompt)
    ):
        return
    level = (ZH if zh else TITLES)[k]

    def link(r):
        group = r.get("index")
        return "/study?" + urlencode(
            dict(
                id=i, tab="pair", group=k, gene=x + "," + y, index=0 if group is None else group + 1
            )
        )

    def label(r):
        return r.get("label", t("全项目", "All profiles"))

    def marginal(r, axis):
        measured = r[axis + "_measured"]
        return (
            data[axis]
            + " "
            + (f"{r[axis + '_positive']:,}/{measured:,}" if measured else t("未测量", "unmeasured"))
        )

    def facts(r):
        n = r["shared"]
        if n == 0:
            return t(
                "没有同时测量两个基因的表达谱，无法估计双阳性比例或相关性。",
                "No profile measured both genes. Co-detection and correlation cannot be estimated.",
            )
        fraction = f"{r['both']:,}/{n:,} ({answers77.pct(r['pct'])})"
        text = t(
            f"在同时测量两个基因的表达谱中，双阳性为 {fraction}。",
            f"Both genes were detected in {fraction} of jointly measured profiles.",
        )
        if r["r"] is not None:
            text += f" Pearson r = {r['r']:.4g}" + t("。", ".")
        elif n < 5:
            text += t(
                " 共测不足 5 条，未估计相关系数。",
                " Fewer than five profiles were jointly measured, so r is unavailable.",
            )
        else:
            text += t(
                " 至少一个基因的测量值没有变异，相关系数未定义。",
                " At least one gene had constant values, so r is undefined.",
            )
        return text

    caption = " · ".join([project, level, label(focus), x + " × " + y])
    entries = []

    def record(r):
        stats = {
            key: r[key]
            for key in (
                "profiles",
                "x_measured",
                "y_measured",
                "x_positive",
                "y_positive",
                "shared",
                "both",
                "x_only",
                "y_only",
                "neither",
                "pct",
                "r",
            )
        }
        stats.update(
            project=project,
            study=i,
            level=k,
            group_index=r.get("index"),
            group=r.get("label", ""),
            x=x,
            y=y,
        )
        marg = marginal(r, "x") + ", " + marginal(r, "y")
        entries.append(
            dict(
                kind="Gene pair",
                id="J" + str(len(entries) + 1),
                title=label(r) + " · " + project,
                finding=facts(r)
                + t(
                    f" 各自检出数 / 测量数为 {marg}。", f" Detected / measured separately, {marg}."
                ),
                url=link(r),
                stats=stats,
            )
        )

    record(focus)
    lead = caption + " · " + facts(focus)
    if SPLIT.search(prompt) and focus["shared"]:
        u, w, n = (focus[key] for key in ("x_only", "y_only", "neither"))
        lead += t(
            f" 仅检出 {x} 的有 {u:,} 条，仅检出 {y} 的有 {w:,} 条，两者都未检出的有 {n:,} 条。",
            f" {x} alone was detected in {u:,} profiles, {y} alone in {w:,}, and neither in {n:,}.",
        )
    tip = t(
        "切换分群查看双阳性比例及其分母。",
        "Compare the co-detection fractions and denominators by population.",
    )
    if not focus["shared"]:
        tip = t(
            "可分别查看两个基因的测量范围。", "Check each gene’s measurement coverage separately."
        )
    if rank:
        corr = bool(CORR.search(prompt))
        low = bool(answers77.LOW.search(prompt))

        def value(r):
            return r["r"] if corr else Fraction(r["both"], r["shared"])

        ranked = sorted(
            (r for r in data["rows"] if (r["r"] is not None if corr else r["shared"] > 0)),
            key=value,
            reverse=not low,
        )
        metric = "Pearson r" if corr else t("双阳性比例", "co-detection fraction")
        if ranked:
            entries.clear()
            for r in ranked[:4]:
                record(r)
            best = ranked[0]
            ties = sum(value(r) == value(best) for r in ranked)
            extreme = t("最低", "lowest") if low else t("最高", "highest")
            prefix = label(best) + (
                t(f" 等 {ties} 个群体并列", f" and {ties - 1} other populations tied for the ")
                if ties > 1
                else t(" 的", " had the ")
            )
            lead = (
                project
                + " · "
                + level
                + " · "
                + x
                + " × "
                + y
                + " · "
                + t(f"{prefix}{metric}{extreme}。", f"{prefix}{extreme} {metric}. ")
                + facts(best)
            )
            if best["shared"] < 10:
                tip = t(
                    f"首位只有 {best['shared']} 条共同测量记录。请结合各组分母比较。",
                    f"The first estimate has only {best['shared']} jointly measured profiles. Compare group sizes alongside the rates.",
                )
        else:
            lead = (
                caption
                + " · "
                + t(f"没有可比较{metric}的群体。", f"No population has an estimable {metric}. ")
                + facts(focus)
            )
    if not rank and CORR.search(prompt) and focus["r"] is not None:
        tip = t(
            "双阳性比例描述检出重叠，Pearson r 描述两个基因的表达量是否线性同变。",
            "Co-detection counts profiles positive for both genes. Pearson r measures how their expression levels vary together.",
        )
    if STATS.search(prompt):
        lead += t(
            " 这里未进行供者层面的显著性检验。",
            " No donor-level significance test was performed here.",
        )
    out = answers77.wrap(v, history, zh, caption, link(focus), entries, lead, tip, [x, y])
    out["version"] = "HiMOAgent 78"
    out["trace"][0]["role"] = "Joint measurement"
    return out


def install(agent, atlas):
    prior = agent.run

    def run(question, online=False, emit=None, history=(), chart=None):
        if isinstance(chart, dict):
            if chart.get("kind") == "pair":
                result = answer(atlas, question, chart, history)
                if result:
                    return result
                chart = None
            elif chart.get("kind") == "expression":
                pair = as_pair(atlas, question, chart)
                if pair:
                    result = answer(atlas, question, pair, history)
                    if result:
                        return result
        return prior(question, online, emit, history, chart)

    agent.run = run
