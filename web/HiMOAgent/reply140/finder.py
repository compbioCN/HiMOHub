"""Directional evidence in the released donor tests, one model per gene and source."""

from functools import lru_cache
from collections import defaultdict
from urllib.parse import urlencode
import numpy as np
from rank104 import rank104 as registry
from rank104 import scope104
from guard89 import guard89
import free86, threshold108, drill106
import re


@lru_cache(maxsize=1)
def index():
    genes, offsets, model, stats = registry.clinical70._effects()
    names = [None] * len(genes)
    for name, i in genes.items():
        names[i] = name
    if None in names or len(offsets) != len(names) + 1:
        raise ValueError("Gene index mismatch")
    return names, offsets, model, stats


@lru_cache(maxsize=128)
def positions(i):
    names, offsets, models, stats = index()
    locations = np.flatnonzero(models == i)
    geneid = np.searchsorted(offsets[1:], locations, side="right")
    if len(geneid) > 1 and np.any(geneid[1:] <= geneid[:-1]):
        raise ValueError("Ambiguous gene label")
    geneid.flags.writeable = locations.flags.writeable = False
    return geneid, locations


def candidates(dx, category, site, level, cell):
    labels, controls, pop = registry._reference()
    if dx not in labels or category not in ("control", "healthy"):
        raise ValueError("Invalid scope")
    if site and site not in registry.clinical70.SITES:
        return []
    if level != "all" and (level, cell) not in pop or level == "all" and cell:
        return []
    ids = {m["key"]: i for i, m in enumerate(registry.clinical70._catalog()[1])}
    result = []
    for m in sorted(controls, key=registry.representative_key):
        if (
            m["dx"] != dx
            or site
            and m["site"] != site
            or m["level"] != level
            or cell
            and cell != m["label"]
        ):
            continue
        if category == "healthy" and m["ref"].strip().casefold() not in registry.HEALTHY:
            continue
        result.append((ids[m["key"]], m))
    return result


def find(
    dx,
    category="control",
    site="",
    level="all",
    cell="",
    direction="higher",
    metric108=("q", "<", 0.05),
    minimum=1,
    limit=15,
    export=False,
):
    models = candidates(dx, category, site, level, cell)
    sources = defaultdict(list)
    for i, m in models:
        sources[m["source"] or m["project"]].append((i, m))
    if not sources:
        return
    metric, op, x = metric108
    if (
        metric not in ("p", "q")
        or op not in ("≤", "<")
        or not 0 < x <= 1
        or direction not in ("higher", "lower")
        or minimum not in (1, 2)
    ):
        raise ValueError("Invalid criterion")
    sign = 1 if direction == "higher" else -1
    names, offsets, _, stats = index()
    width = len(names)
    measured, hits, opposite = np.zeros((3, width), dtype="i4")
    worst = np.zeros(width, dtype=float)
    chosen = []
    for source, entries in sources.items():
        seen = np.zeros(width, dtype=bool)
        for i, m in entries:
            ids, where = positions(i)
            if len(ids) != m["genes"]:
                raise ValueError("Incomplete gene index")
            take = ~seen[ids]
            ids = ids[take]
            if not len(ids):
                continue
            observed = where[take]
            seen[ids] = True
            values = stats[observed]
            score = values[:, 3 if metric == "p" else 4]
            passed = score < x if op == "<" else score <= x
            pos = (values[:, 0] * sign > 0) & passed
            neg = (values[:, 0] * sign < 0) & passed
            measured[ids] += 1
            hits[ids] += pos
            opposite[ids] += neg
            worst[ids[pos]] = np.maximum(worst[ids[pos]], score[pos])
            chosen.append((ids, observed, m))
    order = sorted(
        np.nonzero(hits >= minimum)[0],
        key=lambda i: (-int(hits[i]), int(opposite[i]), float(worst[i]), names[i]),
    )
    if export:
        return [
            dict(
                gene=names[k],
                dx=dx,
                reference=category,
                site=site,
                level=level,
                cell=cell,
                direction=direction,
                metric=metric,
                operator="lt" if op == "<" else "le",
                cutoff=x,
                min_sources=minimum,
                matching_sources=int(hits[k]),
                opposite_sources=int(opposite[k]),
                tested_sources=int(measured[k]),
                eligible_sources=len(sources),
                eligible_models=len(models),
                supporting_models_max_value=float(worst[k]),
                view=registry.gene_link(names[k], dx, category, level, cell, site),
            )
            for k in order
        ]
    records = []
    for k in order[:limit]:
        sym = names[k]
        origin = registry.gene_link(sym, dx, category, level, cell, site)
        reps = []
        for ids, where, m in chosen:
            p = ids.searchsorted(k)
            if p == len(ids) or ids[p] != k:
                continue
            item = dict(
                m,
                gene=sym,
                url=m["url"] + "&" + urlencode({"gene": sym}),
                **dict(zip(registry.clinical70.MEASURES, stats[where[p]].tolist())),
            )
            reps.append(registry._evidence(item, origin))
        records.append(
            dict(
                gene=sym,
                models=reps,
                url=origin,
                requested=int(hits[k]),
                opposite=int(opposite[k]),
                measured=int(measured[k]),
            )
        )
    return dict(
        records=records,
        models=len(models),
        sources=len(sources),
        tested=int((measured > 0).sum()),
        passing=len(order),
        tested_twice=int((measured >= 2).sum()),
        multiple=int((hits >= 2).sum()),
        mixed=int(((hits > 0) & (opposite > 0)).sum()),
    )


def rx(pat):
    return re.compile(pat, re.I)


GENES = rx(
    scope104.latin(
        "which (?:other )?genes|what genes|show (?:me )?(?:the )?(?:genes|upregulated genes|downregulated genes)|list (?:the )?genes"
    )
    + "|哪些(?:差异表达|差异|显著)?基因|哪些(?:基因)?(?:上调|下调)的?基因|(?:上调|下调)的?基因有(?:哪些|什么)|列出(?:显著)?(?:上调|下调)?的?基因"
)
MULTI = rx(
    scope104.latin("(?:in |with |by )?at least (?:2|two) sources|multiple sources")
    + r"|(?:至少|有至少)?(?:2|两|二|多)个来源(?:均|共同|支持|复现|重复)?"
)
EXTRA = rx(
    r"(?:中的|里的|的|有什么|有哪些|有|请|列出|通过|明显|数据|差异|支持|至少|看)|\b(?:supported|sources|by|detected in)\b"
)


def parse(a, q):
    text = free86.normalize(q).strip(" ?？.。!")
    frame = GENES.search(text)
    if not frame:
        return
    up = bool(scope104.UP.search(text))
    down = bool(scope104.DOWN.search(text))
    if up == down:
        return
    req = a.route(text)
    if len(req["diseases"]) != 1 or req["accessions"] or req["programs"] or req["probes"]:
        return
    code = req["diseases"][0]
    dx = a.dx[code]
    name = scope104.latin(re.escape(dx["label"]) + "|" + re.escape(code))
    patterns = [name, re.escape(dx["disease"])]
    if code == "CD":
        patterns.insert(0, scope104.latin("Crohn['’]s disease"))
    if code == "SLE":
        patterns.append(scope104.latin("lupus"))
    # Consume the named disease exactly once, and require an unambiguous orientation.
    text, n = rx("|".join(patterns)).subn(" ", text)
    if n != 1:
        return
    crit = threshold108.extract(text)
    metric = ("q", "<", 0.05)
    if crit:
        text, metric = crit
    else:
        if threshold108.METRIC.search(text):
            return
    minimum = 2 if MULTI.search(text) else 1
    text = MULTI.sub(" ", text)
    text = GENES.sub(" ", text)
    if (
        scope104.EXTREME.search(text)
        or scope104.REVERSE.search(text)
        or scope104.OTHER.search(text)
    ):
        return
    if rx(
        r"(?<![a-z])(?:in|among|for) (?:healthy |study )?(?:controls?|donors?)|(?:健康|对照|参照)(?:组|供者|人)?(?:高于|低于|上调|下调|升高|降低)病例"
    ).search(text):
        return
    work = scope104.HEALTH.sub(" ", text)
    category = "healthy" if work != text else "control"
    if category == "healthy" and scope104.CONTROL.search(work):
        return
    work = scope104.CONTROL.sub(" ", work)
    work = scope104.UP.sub(" ", scope104.DOWN.sub(" ", work))
    work = re.sub(r"([TB]|NK) *(淋巴)?细胞", r"\1\2细胞", work, flags=re.I)
    work, sites = scope104._find(work, scope104.SITES)
    work, cells = scope104._find(work, scope104.CLASSES)
    if len(cells) > 1 or len(sites) > 1:
        return
    work = EXTRA.sub(" ", scope104.FILL.sub(" ", work))
    if work.strip():
        return
    return dict(
        code=code,
        site=sites[0] if sites else "",
        cell=cells[0] if cells else "",
        level="class" if cells else "all",
        category=category,
        minimum=minimum,
        metric108=metric,
        direction="higher" if up else "lower",
    )


_COUNT = re.compile(
    r"(?:这(?:里|些))?(?:一共|共|总共)?(?:包含|有|来自|是|涉及)?(?:几|多少)个?(?:独立的?)?(?:来源组?|队列|研究|项目)(?:的数据)?|(?:哪些|哪几个)(?:来源组?|研究|项目|队列)|(?:(?:how many|which) (?:independent )?(?:cohorts|studies|sources|source groups|projects))(?: (?:are there|were included))?",
    re.I,
)


def count_query(q):
    text = " ".join(free86.normalize(q).split()).strip(" ?？.。!！")
    return bool(_COUNT.fullmatch(text))


def update(a, q):
    if count_query(q):
        return dict(show_models=True)
    if free86.normalize(q).strip(" ?？.。!！").casefold() in (
        "show genes",
        "back to genes",
        "查看基因",
        "返回基因列表",
    ):
        return dict(show_models=False)
    bare = free86.normalize(q).strip(" ?？.。!").casefold()
    if bare in (
        "只看至少两个来源",
        "只看两个以上来源",
        "至少两个来源",
        "至少两个来源支持",
        "至少2个来源",
        "at least two sources",
        "at least 2 sources",
        "only genes supported by at least two sources",
        "only replicated genes",
    ):
        return dict(minimum=2)
    if bare in (
        "至少一个来源",
        "at least one source",
        "one or more sources",
        "any source",
        "任一来源",
        "所有来源",
    ):
        return dict(minimum=1)
    if bare in ("all tissues", "all sites", "所有组织", "全部组织"):
        return dict(site="")
    if bare in ("all cell types", "all cells", "所有细胞", "所有细胞类型", "全部细胞"):
        return dict(cell="", level="all")
    change = drill106.update(a, q)
    if not change:
        return
    code = change.get("dx106")
    if code:
        return dict(code=code)
    if change.keys() <= set(
        ("direction", "site", "cell", "level", "category", "metric108", "error")
    ):
        return change


def request(a, q, h):
    first = parse(a, q)
    if first:
        return first, None
    if not h or len(q) > 115:
        return None, None
    patch = update(a, q)
    if not patch:
        return None, None
    changes = [patch]
    for i in range(len(h) - 1, max(-1, len(h) - 21), -1):
        row = h[i]
        text = row.get("question", "")
        if not isinstance(text, str) or not free86.supported(text):
            break
        first = parse(a, text)
        if first:
            for change in reversed(changes):
                first.update(change)
            return first, i + 1
        if row.get("reset"):
            break
        item = update(a, text)
        if not item or item.get("error"):
            break
        changes.append(item)
    return None, None


def report(a, q, h, parsed, origin):
    d = guard89.prompt(q, h, "entity")
    d["version"] = "HiMOAgent 117"
    if parsed.get("error"):
        d["result"]["answer"] = parsed["error"]
        return d
    zh = d["scope"]["zh"]
    t = lambda en, cn: cn if zh else en
    options = parsed.copy()
    code = options.pop("code")
    dx = a.dx[code]
    options["dx"] = dx["disease_id"]
    models_only = options.pop("show_models", False) and count_query(q)
    ref = (
        t("healthy controls", "健康对照")
        if options["category"] == "healthy"
        else t("study controls", "研究对照")
    )
    topic = " · ".join(
        x
        for x in [
            dx["disease" if zh else "label"],
            options["site"].replace("_", " "),
            options["cell"] or t("All cell types", "全部细胞"),
            ref,
        ]
        if x
    )
    d["memory"].update(
        topic=topic,
        intent="directional_genes",
        from_turn=origin,
        source_turns=[origin] if origin else [],
        reset=origin is None,
    )
    d["scope"].update(
        genes=[], populations=[options["cell"]] if options["cell"] else [], diseases=[code]
    )
    if models_only:
        models = [
            m
            for _, m in candidates(
                options["dx"],
                options["category"],
                options["site"],
                options["level"],
                options["cell"],
            )
        ]
        if models:
            return model_report(d, topic, t, models, code, options)
        results = None
    else:
        results = find(**options)
    if not results:
        d["result"]["answer"] = topic + t(
            " · No matching donor model.", " · 没有符合条件的供者模型。"
        )
        return d
    rows = results.pop("records")
    key, op, value = options.pop("metric108")
    label = (t("Nominal P", "未校正 P") if key == "p" else "BH q") + f" {op} {value:.14g}"
    n = results["tested"]
    high = options["direction"] == "higher"
    verb = t("higher", "升高") if high else t("lower", "降低")
    many = options["minimum"] == 2
    goal = (
        t("at least two sources", "至少两个来源")
        if many
        else t("at least one source", "至少一个来源")
    )
    k = results["passing"]
    multiple = results["multiple"]
    measured = results["tested_twice"]

    def detail(row):
        n, k = row["requested"], row["measured"]
        return row["gene"] + t(f" ({n}/{k} sources)", f"（{n}/{k} 个来源）")

    top = ("、" if zh else ", ").join(detail(r) for r in rows[:3])
    intro = topic + " · " + label + " · "
    basis = (
        t(
            f"{measured:,} genes tested in two or more sources",
            f"至少在两个来源中受检的 {measured:,} 个基因",
        )
        if many
        else t(f"{n:,} tested genes", f"{n:,} 个受检基因")
    )
    if not k and many and not measured:
        line = t("No gene was tested by at least two sources.", "没有基因在至少两个来源中受检。")
    elif k:
        line = t(
            f"{k:,} of {basis} showed {verb} expression in {goal}.",
            f"{basis}中，{k:,} 个在{goal}表达{verb}。",
        )
        if many and measured != n:
            line += t(f" {n:,} genes were tested overall.", f"全部来源共检验 {n:,} 个基因。")
        if not many and results["sources"] > 1:
            line += t(
                f" {multiple:,} had support from at least two sources.",
                f"其中 {multiple:,} 个得到至少两个来源支持。",
            )
        line += t(" Examples include ", " 例如 ") + top + t(".", "。")
    else:
        line = t(
            f"None of {basis} showed {verb} expression at this cutoff in {goal}.",
            f"{basis}中，没有基因在{goal}达到当前阈值且表达{verb}。",
        )
    path = "/api/genes117.tsv?" + urlencode(
        dict(options, metric=key, op="le" if op == "≤" else "lt", cutoff=value)
    )
    d["screen117"] = dict(
        results, **options, label=label, metric=key, op=op, value=value, export=path if k else ""
    )
    records = []
    for i, row in enumerate(rows):
        text = (
            detail(row)
            + " · "
            + label
            + t(
                f" · opposite direction in {row['opposite']}", f" · 反方向 {row['opposite']} 个来源"
            )
        )
        records.append(
            dict(
                kind="Directional gene", id="G" + str(i + 1), title=row["gene"], finding=text, **row
            )
        )
    d["records"] = records
    d["result"].update(
        answer=intro + line,
        ids=[r["id"] for r in records[:3]],
        mode="records",
        evidence=[],
        next="",
    )
    return d


def install(a):
    if getattr(a, "_finder117", False):
        return
    run = a.run

    def routed(question, online=False, emit=None, history=(), chart=None):
        if (
            not online
            and chart is None
            and isinstance(question, str)
            and free86.supported(question)
        ):
            params, i = request(a, question, history)
            if params:
                return report(a, question, history, params, i)
        return run(question, online, emit, history, chart)

    a.run = routed
    a._finder117 = True


def download(query):
    from urllib.parse import parse_qs

    raw = parse_qs(query, max_num_fields=10, keep_blank_values=True)
    if set(raw) != {
        "dx",
        "site",
        "cell",
        "level",
        "category",
        "direction",
        "minimum",
        "metric",
        "op",
        "cutoff",
    } or any(len(v) != 1 for v in raw.values()):
        raise ValueError("Specify one gene screen")
    fields = {k: v[0] for k, v in raw.items()}
    metric, op, threshold = fields.pop("metric"), fields.pop("op"), float(fields.pop("cutoff"))
    if op not in ("le", "lt"):
        raise ValueError("Unknown operator")
    fields["minimum"] = int(fields["minimum"])
    result = find(**fields, metric108=(metric, "≤" if op == "le" else "<", threshold), export=True)
    if not result:
        raise ValueError("No matching results")
    return result


def model_report(d, topic, t, models, code, options):
    """Count models directly in the catalog. Never rerun the gene screen for a count."""
    fields = "project source key tissue case ref n_case n_ref paired level label mode url".split()
    rows = [{k: m[k] for k in fields} for m in models]
    for r in rows:
        r["source"] = r["source"] or r["project"]
    rows.sort(key=lambda r: (r["source"], r["project"], r["key"]))
    n = len({r["source"] for r in rows})
    p = len({r["project"] for r in rows})
    m = len(rows)

    def en(k, label):
        return f"{k} {label}" + ("s" if k != 1 else "")

    line = t(
        f"{en(n, 'source group')}, {en(p, 'project')} and {en(m, 'donor model')}. Source groups do not establish donor independence.",
        f"{n} 个来源组，{p} 个项目，{m} 个供者模型。来源按研究标识合并，供者可能重叠。",
    )
    evidence = []
    for r in rows:
        if evidence and r["source"] == evidence[-1]["source"]:
            continue
        evidence.append(
            dict(
                id="D" + str(len(evidence) + 1),
                kind="Source group",
                title=r["project"],
                source=r["source"],
                finding=f"{r['tissue']} · {r['case']} vs {r['ref']}",
                url=r["url"],
            )
        )
        if len(evidence) == 3:
            break
    d.update(
        version="HiMOAgent 140",
        records=evidence,
        models140=dict(
            rows=rows, code=code, sources=n, projects=p, category=options["category"], topic=topic
        ),
    )
    d["result"].update(
        answer=topic + " · " + line,
        ids=[r["id"] for r in evidence],
        mode="records",
        evidence=[],
        next="",
    )
    return d
