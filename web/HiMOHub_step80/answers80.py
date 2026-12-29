"""Program-level answers on released bulk comparisons. Keep pathway scores, member genes and controls distinct."""

from urllib.parse import urlencode
from datetime import datetime, timezone
import re
import scoped71
from context66 import RESET, _ordinal
from research66 import blocked, search
from immune69 import loc, brief
from atlas73 import CLINIC


def rx(pattern):
    return re.compile(pattern, re.I)


HEALTH = rx(r"健康|\bhealthy\b")
ALL = rx(
    r"全部参照|所有参照|全部对照|所有对照|所有来源|全部来源|不限对照|不限定健康|all (?:references?|studies|comparators?|sources?|controls?)|regardless of"
)
PROGRAM = rx(r"程序|模块|特征集|(?<![a-z0-9])PF\d+|\bprograms?\b|\bsignatures?\b|\bmodules?\b")
ICAM = rx(
    r"(?<![a-z0-9])ICAM1(?:[-–— ]*(?:associated|related|相关))?\s*(?:programs?\b|modules?\b|signatures?\b|程序|模块)"
)
FOLLOW = rx(
    r"^(?:只看|改成|换成|那|继续|如果|仅|比较|哪个|各|both|which|what about|and |how about|show|just |only |are |is |do |does |compare|and in |now )|都|两者|两个|各自|二者|这两|呢|有多少|来源|\bboth\b|\bthey\b|\bthem\b|source|contrast"
)
SKIP = rx(
    r"机制|细胞类型|细胞大类|细胞群|哪个细胞|哪些细胞|评分方法|基因集|相关性|成员|假说|设计|空间|干预|治疗|用药|蛋白质组|因果|设计|单细胞|甲基化|\bmember|which cells?|cell types?|which genes?|how (?:do|can|to)|design|mechanism|hypothes|spatial|single.cell|methylation|therap|treatment|protein|correlat|proteom|across all diseases|drug|mutat"
)
POINT = rx(
    r"这[个项张里两些]|多少|来源|哪些|显著|解读|结果|解释|变化|比例|上调|下调|共同|相同|一致|程序|证据|数目|校正|explain|sources?|higher|lower|view|this|these|concord|significan|change|both|evidence|direction|program"
)
LABEL = {
    "PF068": ("ICAM1 相关程序", "ICAM1-associated program"),
    "PF004": ("干扰素程序", "Interferon response"),
    "PF011": ("S100 程序", "S100 response"),
}


def clean(q):
    # Match a named program before the parser extracts the ICAM1 gene.
    q = ICAM.sub(" PF068 ", q)
    if PROGRAM.search(q):
        q = re.sub(
            r"(?<![a-z0-9])ICAM1(?:[-–— ]associated)?(?=\s*(?:和|与|及|/|、|and)\s*(?:干扰素|IFN|interferon|S100\b))",
            " PF068 ",
            q,
            flags=re.I,
        )
    return q


def view(dx, site, p, other="", healthy=False):
    f = dict(kind="bulk", a=dx, siteA=site, b=dx, siteB=site, program=p)
    if healthy:
        f["ref80"] = "healthy"
    if other:
        f["programB"] = other
    return f


def link(v):
    return "/program-compare?" + urlencode({k: x for k, x in v.items() if k != "kind"})


def pair(v):
    return [(v["a"], v["siteA"]), (v["b"], v["siteB"])]


def goes(q):
    return not (blocked(q) or CLINIC.search(q) or SKIP.search(q))


def zh(q):
    return bool(re.search("[一-鿿]", q))


def eligible(p):
    return (
        not any(
            p[k]
            for k in (
                "genes",
                "accessions",
                "populations",
                "probes",
                "methyl",
                "spatial",
                "design",
                "marker",
            )
        )
        and not p.unknown_program69
    )


class Programs:
    def __init__(self, agent, release, eng):
        self.a, self.eng = agent, eng
        self.codes = {name: key for key, name in eng.names.items()}
        self.tests = {(r["dx"], r["site"]) for r in release.programs["rows"]}
        self.dx = {v["disease_id"]: k for k, v in agent.dx.items()}
        self.tested = set(release.programs["programs"])

    def validate(self, v):
        if set(v) - {"programB", "ref80"} != scoped71.PAIR:
            raise ValueError
        scoped71.simple(v, set(v))
        if "ref80" in v and v["ref80"] != "healthy":
            raise ValueError
        if v["program"] not in self.tested or not all(k in self.tests for k in pair(v)):
            raise ValueError
        if "programB" in v and (
            len(set(pair(v))) != 1
            or v["programB"] not in self.tested
            or v["program"] == v["programB"]
        ):
            raise ValueError

    def current(self, q, h, v):
        self.validate(v)
        if not goes(q):
            return
        p = self.a.route(q)
        if not eligible(p) or not (POINT.search(q) or ALL.search(q) or HEALTH.search(q)):
            return
        if set(p["diseases"]) - {self.dx[d] for d, s in pair(v)} or set(p.tissues) - {
            s for d, s in pair(v)
        }:
            return
        if set(p["programs"]) - {self.eng.names[v[k]] for k in ("program", "programB") if k in v}:
            return
        selected = v.copy()
        if ALL.search(q):
            selected.pop("ref80", None)
        elif HEALTH.search(q):
            selected["ref80"] = "healthy"
        return self.answer(q, h, selected, chart=True)

    def free(self, q, h):
        if (
            not goes(q)
            or _ordinal(q)
            or not (PROGRAM.search(q) or HEALTH.search(q) or h and FOLLOW.search(q))
        ):
            return
        p = self.a.route(q)
        if not eligible(p) or len(p["diseases"]) > 1 or len(p.tissues) > 1:
            return
        names = list(p["programs"])
        dx = list(p["diseases"])
        sites = list(p.tissues)
        all_refs = ALL.search(q)
        healthy = bool(HEALTH.search(q) and not all_refs)
        inherited = False
        if h and FOLLOW.search(q) and not RESET.search(q) and not (dx and names):
            prev = h[-1].get("scope", {})
            codes = prev.get("diseases") or []
            old = prev.get("programs") or []
            if (
                len(codes) == 1
                and codes[0] in self.a.dx
                and 1 <= len(old) <= 2
                and all(x in self.codes for x in old)
                and not prev.get("genes")
            ):
                if not names:
                    names = old
                if not dx:
                    dx = codes
                inherited = True
                for row in reversed(h[-6:]):
                    if row.get("scope", {}).get("diseases") != codes:
                        break
                    t = row["question"]
                    if not sites and dx == codes:
                        s = self.a.route(t).tissues
                        if len(s) == 1:
                            sites = list(s)
                    if not all_refs and not healthy:
                        if ALL.search(t):
                            all_refs = True
                        elif HEALTH.search(t):
                            healthy = True
                    if row.get("reset"):
                        break
        if (
            len(dx) != 1
            or not 1 <= len(names) <= 2
            or len(set(names)) != len(names)
            or any(n not in self.codes for n in names)
        ):
            return
        ids = [self.codes[n] for n in names]
        if not set(ids) <= self.tested or len(names) == 1 and not healthy and not inherited:
            return
        disease = self.a.dx[dx[0]]["disease_id"]
        choices = [site for d, site in self.tests if d == disease]
        if not choices:
            return
        if sites:
            if sites[0] not in choices:
                return
            site = sites[0]
        else:
            # Pick by available paired coverage only, never by P or effect direction.
            def weight(s):
                if len(ids) == 2:
                    m = self.eng.paired(disease, s, *ids, healthy=healthy)
                    return (-m["common_contrasts"], -m["a"]["blocks"] - m["b"]["blocks"], s)
                return (-self.eng.resolve(disease, s, *ids, healthy=healthy)["blocks"], s)

            site = min(choices, key=weight)
        v = view(disease, site, ids[0], ids[1] if len(ids) == 2 else "", healthy)
        out = self.answer(q, h, v, automatic=not sites, inherited=inherited)
        if not sites and len(choices) > 1:
            other = [s.replace("_", " ") for s in sorted(choices) if s != site]
            out["result"]["next"] = (
                ("还可按部位追问，" if zh(q) else "Other sites to query include ")
                + ", ".join(other)
                + ("。" if zh(q) else ".")
            )
        return out

    def answer(self, q, h, v, chart=False, automatic=False, inherited=False):
        self.validate(v)
        chinese = zh(q)

        def t(c, e):
            return c if chinese else e

        healthy = "ref80" in v
        key = v["program"]
        contexts = list(dict.fromkeys(pair(v)))
        codes = [key] + ([v["programB"]] if "programB" in v else [])

        def name(pid):
            return LABEL[pid][0 if chinese else 1] if pid in LABEL else self.eng.names[pid]

        def place(dx, site):
            d = self.a.dx[self.dx[dx]]
            return (
                (d["disease"] if chinese else d["label"])
                + " · "
                + loc(dict(zh=chinese), site).replace("_", " ")
            )

        preset = (
            t("明确健康对照", "Healthy references") if healthy else t("全部参照", "All references")
        )
        groups = [self.eng.resolve(d, s, c, healthy) for c in codes for d, s in contexts]
        title = (
            " / ".join([place(*k) for k in contexts])
            + " · "
            + " + ".join(name(c) for c in codes)
            + " · "
            + preset
        )
        records = []
        for r in groups:
            d, s, pid = r["dx"], r["site"], r["program"]
            for src in r["sources"]:
                label = brief(src["project"]) + " · " + name(pid) + " · " + s.replace("_", " ")
                line = f"{src['group1']} vs {src['group0']} · {src['case']} vs {src['ref']} {src['unit']} · Δ {src['effect']:+.3g} · BH q = {scoped71.probability(src['q'])}"
                stats = dict(
                    dx=d,
                    site=s,
                    program=pid,
                    reference_filter="healthy" if healthy else "all",
                    **src,
                )
                records.append(
                    dict(
                        kind="Program source",
                        title=label,
                        finding=line,
                        url="/assay?idx=" + str(src["id"]),
                        stats=stats,
                    )
                )
        joined = None
        if len(codes) == 2:
            joined = self.eng.paired(*contexts[0], *codes, healthy=healthy)
        head = title + " · "
        if automatic:
            head = t("按可用来源数选取的部位为", "Site with greatest coverage · ") + head
        lines = []

        def single(r):
            title = (
                name(r["program"])
                if len(codes) > 1
                else place(r["dx"], r["site"])
                if len(contexts) > 1
                else ""
            )
            if title:
                title += " · "
            if r["status"] == "no_context":
                return title + t(
                    "未收录该程序的汇总检验。", "No bulk test is available for this program."
                )
            if not r["blocks"]:
                return title + t(
                    "未找到明确健康参照。", "No reference was explicitly labeled healthy."
                )
            pos, neg, hi, lo = [r[k] for k in ("positive", "negative", "higher_bh", "lower_bh")]
            if pos == r["blocks"] or neg == r["blocks"]:
                n = r["blocks"]
                cn, en = ("较高", "higher") if pos else ("较低", "lower")
                if n == 1:
                    s = r["sources"][0]
                    return (
                        title
                        + brief(s["project"])
                        + f" · Δ {s['effect']:+.3g} (BH q = {scoped71.probability(s['q'])})"
                        + t("。", ".")
                    )
                return title + t(
                    f"{n} 项比较均{cn}，其中 {hi + lo} 项达到 BH q < 0.05。",
                    f"All {n} estimates were {en}, with {hi + lo} meeting BH q < 0.05.",
                )
            return title + t(
                f"有 {pos} 项较高、{neg} 项较低，其中分别有 {hi} 项和 {lo} 项的 BH q < 0.05。",
                f"{pos} higher and {neg} lower estimates, with {hi} and {lo} meeting BH q < 0.05, respectively.",
            )

        if joined and joined["common_contrasts"]:
            n, up, down, opp, hu, hd = [
                joined[k]
                for k in (
                    "common_contrasts",
                    "both_positive",
                    "both_negative",
                    "opposite",
                    "both_higher_bh",
                    "both_lower_bh",
                )
            ]
            if n == 1:
                a, b = [joined["pairs"][0][k] for k in ("a", "b")]
                if opp:
                    lines.append(
                        t(
                            "唯一共同比较中，两个程序方向相反。",
                            "The only matched comparison showed opposite directions.",
                        )
                    )
                lines.append(
                    (t("仅一项共同比较，", "One matched comparison in ") if not opp else "")
                    + brief(a["project"])
                    + " · "
                    + ", ".join(
                        f"{name(c)} Δ {r['effect']:+.3g} (q = {scoped71.probability(r['q'])})"
                        for c, r in zip(codes, (a, b))
                    )
                    + t("。", ".")
                )
            else:
                if up == n or down == n:
                    cn, en = ("升高", "higher") if up else ("降低", "lower")
                    lines.append(
                        t(
                            f"在 {n} 项相同来源、相同分组的比较中，两项程序均{cn}。",
                            f"Both programs were {en} in all {n} matched contrasts.",
                        )
                    )
                else:
                    lines.append(
                        t(
                            f"两项程序共有 {n} 个匹配比较，其中 {up} 个均升高、{down} 个均降低、{opp} 个方向相反。",
                            f"Across {n} matched contrasts, both estimates were higher in {up}, both lower in {down} and opposite in {opp}.",
                        )
                    )
                lines.append(
                    t(
                        f"其中 {hu + hd} 项比较的两个程序方向一致且各自的 BH q < 0.05。",
                        f"In {hu + hd} contrasts, both programs changed in the same direction with BH q < 0.05 for each.",
                    )
                )
            common = {
                (m["a"]["block"], m["a"]["project"], m["a"]["contrast"]): i
                for i, m in enumerate(joined["pairs"])
            }
            for r in records:
                s = r["stats"]
                i = common.get((s["block"], s["project"], s["contrast"]))
                s["matched"] = int(i is not None)
                s["match_number"] = i + 1 if i is not None else ""
            records.sort(key=lambda r: r["stats"]["match_number"] or n + 1)
            if re.search(
                r"哪些(?:研究|来源|项目|比较)|哪几项|which (?:sources?|cohorts?|studies|contrasts?)|list (?:the )?(?:sources?|studies)",
                q,
                re.I,
            ):
                matches = joined["pairs"]
                if re.search(r"显著|校正|significan|adjusted|pass|q\s*<", q, re.I):
                    matches = [m for m in matches if max(m["a"]["q"], m["b"]["q"]) < 0.05]
                if re.search("反向|相反|opposite", q, re.I):
                    matches = [m for m in matches if m["a"]["effect"] * m["b"]["effect"] < 0]
                elif re.search("同向|一致|concordant|same direction", q, re.I):
                    matches = [m for m in matches if m["a"]["effect"] * m["b"]["effect"] > 0]
                ids = list(dict.fromkeys(brief(m["a"]["project"]) for m in matches))
                if ids:
                    lines.append(
                        t("涉及 ", "Projects include ")
                        + ", ".join(ids[:8])
                        + (" …" if len(ids) > 8 else t("。", "."))
                    )
                    priority = {m["a"]["block"] for m in matches}
                    records.sort(key=lambda r: r["stats"]["block"] not in priority)
                else:
                    lines.append(
                        t("没有满足这一条件的共同比较。", "No joint contrasts met this condition.")
                    )
            counts = [r["blocks"] for r in groups]
            if counts != [n, n]:
                lines.append(
                    t(
                        f"分别可用 {counts[0]} 项和 {counts[1]} 项。",
                        f"The individual totals were {counts[0]} and {counts[1]}.",
                    )
                )
        else:
            if joined:
                lines.append(
                    t(
                        "未找到同来源、同分组的共同比较。",
                        "No two contrasts matched on source and study arms.",
                    )
                )
            lines.extend(single(r) for r in groups)
            if len(groups) == 2 and not joined:
                records.sort(key=lambda r: (r["stats"]["block"], r["stats"]["site"]))
        for i, rec in enumerate(records):
            rec["id"] = "B" + str(i + 1)
        refs = []
        for r in records:
            if len(refs) >= 4:
                break
            if joined and joined["common_contrasts"] and not r["stats"]["matched"]:
                continue
            refs.append(dict(id=r["id"], label=r["title"], text=r["finding"], url=r["url"]))
        tip = (
            t(
                "下载 TSV 查看来源及原始参照标签。",
                "Download the TSV to inspect the original reference labels.",
            )
            if records
            else t(
                "可切换到全部参照查看已收录的来源。",
                "Check all reference groups for available sources.",
            )
        )
        source = "chart" if chart else "program"
        scope = dict(
            zh=chinese,
            diseases=list(dict.fromkeys(self.dx[k] for k, s in contexts)),
            programs=[self.eng.names[k] for k in codes],
            genes=[],
        )
        meta = dict(
            topic=title,
            available=len(h),
            context_turns=int(inherited),
            reset=not inherited,
            intent=source,
        )
        if inherited:
            meta.update(from_turn=len(h), inherited=["programs"], source_turns=[len(h)])
        response = dict(
            mode="records" if refs else "no_match",
            ids=[r["id"] for r in refs],
            answer=head + " ".join(lines),
            next=tip,
            evidence=refs,
        )
        out = dict(
            version="HiMOAgent 80",
            date=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            scope=scope,
            records=records,
            memory=meta,
            result=response,
            literature=dict(status="off", items=[]),
            trace=[dict(role="Program sources", status="ok", count=len(records))],
            view71=dict(url=link(v), label=title),
        )
        if chart:
            out["chart"] = v
        return out


def install(agent, release, eng):
    p = Programs(agent, release, eng)
    route0, old = agent.route, agent.run

    def route(q):
        return route0(clean(q))

    def run(question, online=False, emit=None, history=(), chart=None):
        out = None
        if (
            isinstance(chart, dict)
            and chart.get("kind") == "bulk"
            and (
                "ref80" in chart
                or "programB" in chart
                or chart.get("a") == chart.get("b")
                and chart.get("siteA") == chart.get("siteB")
                or HEALTH.search(question)
            )
        ):
            out = p.current(question, history, chart)
            chart = None
        if chart is None and not out:
            out = p.free(question, history)
        if not out:
            return old(question, online, emit, history, chart)
        if online:
            params = agent.route(question)
            params.update(out["scope"])
            terms = agent.literature_terms(params)
            if emit:
                emit(dict(phase="database", preview=out["result"]["answer"], scope=out["scope"]))
            out["literature"] = search(terms, 5) if terms else dict(status="no_terms", items=[])
        return out

    agent.route, agent.run = route, run
    return p
