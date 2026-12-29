"""Read-only summaries of the two donor panels on /program-compare.

The web handler validates the program and routes only view-relative questions.
Rebuild both sides from the released index. Never accept client-supplied rows.
"""

import json
import re
from collections import Counter
from functools import lru_cache

import clinical70


SITES = dict(
    Skin="皮肤",
    Colon="结肠",
    Rectum="直肠",
    Blood="血液",
    Lung="肺",
    PBMC="外周血单个核细胞",
    Ileum="回肠",
    Leukocytes="白细胞",
    Synovium="滑膜",
    Synovial_fluid="滑液",
    Sputum="痰液",
    White_matter="白质",
    Liver="肝脏",
    Endometrium="子宫内膜",
    Gingiva="牙龈",
    Cortex="大脑皮层",
    Airway_epithelium="气道上皮",
    Bladder="膀胱",
    Nose="鼻部",
    Duodenum="十二指肠",
    Brain="脑组织",
    Bronchus="支气管",
    Tubulointerstitium="肾小管间质",
    CSF="脑脊液",
    Kidney="肾脏",
    Salivary="唾液腺",
    Heart="心脏",
    Intestine_unspecified="肠道（部位未注明）",
    Muscle="肌肉",
    Oral_mucosa="口腔黏膜",
    Pulp="牙髓",
    Periodontium="牙周组织",
)
POPULATIONS = {
    "All named profiles": "总体",
    "Monocytes / macrophages": "单核细胞／巨噬细胞",
    "T cells": "T 细胞",
    "B cells": "B 细胞",
    "Dendritic cells": "树突状细胞",
    "Epithelial cells": "上皮细胞",
    "Fibroblasts": "成纤维细胞",
    "Mural cells": "血管壁细胞",
    "Endothelial cells": "内皮细胞",
    "Basophils": "嗜碱性粒细胞",
    "Natural killer cells": "自然杀伤细胞",
    "Microglia": "小胶质细胞",
    "Plasma cells / plasmablasts": "浆细胞和浆母细胞群",
    "Erythroid cells": "红系细胞",
    "Hepatocytes": "肝细胞",
    "Platelets / megakaryocytes": "血小板和巨核细胞群",
    "Melanocytes": "黑色素细胞",
    "Mast cells": "肥大细胞",
    "Astrocytes": "星形胶质细胞",
    "Neutrophils": "中性粒细胞",
    "Other glia": "其他胶质细胞",
    "Neurons": "神经元",
    "Oligodendrocytes": "少突胶质细胞",
    "Oligodendrocyte precursors": "少突胶质前体细胞",
    "Cardiomyocytes": "心肌细胞",
    "Blood progenitors": "造血祖细胞",
    "Mesothelial cells": "间皮细胞",
    "Innate lymphoid cells": "固有淋巴细胞",
}
DIRECT = re.compile(
    r"直接(?:比|检|差|对比|看)|(?:两组|两种疾病|两病|组间|两边|这两个组织).{0,8}(?:能否比较|是否可比|谁更高|哪边更高|谁更强|差异显著吗)|(?:direct|head.to.head).{0,20}(?:differ|compar|test|contrast)|compar.{0,20}direct|between (?:the )?(?:two )?(?:diseases|tissues|conditions)",
    re.I,
)
DONORS = re.compile(
    r"是否配对|配对吗|配对设计|几个人|同一(?:人|供者)|\b(?:paired|unpaired|donors?|sample size)\b|供者数|供体数|样本量|多少人|(?:几|多少)(?:个|名|位|例|对)?(?:供者|人|患者|样本|供体)|样本数|几对|donor counts?|sample sizes?|how many (?:paired )?(?:donors?|patients?|participants?|pairs?|samples?)|numbers? of donors?",
    re.I,
)
UP = re.compile(
    r"升高|上调|上升|高表达|增加|增高|(?:^|\W)(?:up(?:[- ]?regulat\w+)?|higher|elevated|increas\w+|positive|rise)\b",
    re.I,
)
DOWN = re.compile(
    r"降低|下降|下调|低表达|减少|减低|(?:^|\W)(?:down(?:[- ]?regulat\w+)?|lower|decreas\w+|reduc\w+|negative|fell)\b",
    re.I,
)
TESTED = re.compile(
    r"共有哪|共同检测|哪些细胞群?都被|共同覆盖|共同测|均测|均检验|交集|都做过|均有数据|覆盖|检测|测了|测过|检验|测试|都测|实测|纳入|共同有|都(?:含|有)|\b(?:measured|tested|overlap|coverage|available|included|profiled|shared cell types?)\b",
    re.I,
)
SIGNAL = re.compile(r"显著|有意义|变化|差异|共同信号|significan|differential|\bchange", re.I)
OTHER = re.compile(
    r"哪些基因|哪个基因|成员基因|which genes?|what genes?|蛋白质组|空间定位|拟时序|细胞通讯|富集分析|招募|用什么药|怎么治疗|should I|protein levels?|proteomic|spatial location|pseudotime",
    re.I,
)
# Generic routing and explicit scope changes run upstream.
MISMATCH = re.compile(r"换成|改成|switch to|instead of", re.I)
STAT = re.compile(
    r"原始\s*p|raw p\b|unadjusted p\b|(?<![a-z])[pq]\s*(?:值|[<>≤≥]|[- ]?values?)|多重校正|多重检验|校正前|校正后|benjamini|multiple (?:testing|comparisons?)|adjusted p\b",
    re.I,
)


@lru_cache(maxsize=1)
def _cn():
    cat = json.loads((clinical70.ROOT / "HiMOHub_step30/index/catalog.json").read_bytes())
    return {r["disease_id"]: r["disease"] for r in cat["diseases"]}


def _name(dx, site, zh):
    if zh:
        return _cn()[dx] + "（" + SITES.get(site, site) + "）"
    tissue = site.replace("_", " ") if site in ("PBMC", "CSF") else site.replace("_", " ").lower()
    return clinical70.diseases()[dx] + " (" + tissue + ")"


def _read(view, side):
    dx, site, gene = view[side.lower()], view["site" + side], view["gene"]
    data = clinical70.query(dx, site, gene)

    def keep(r):
        return (
            view["category"] in ("any", r["category"])
            and view["level"] in ("any", r["level"])
            and (not view.get("pop70") or r["label"] == view["pop70"])
        )

    rows = [dict(r, side=side) for r in data["rows"] if keep(r)]
    if rows:
        return rows, "ok"
    if not data["coverage"]:
        return [], "no_model"
    # A missing gene in a matching model has a different meaning from a missing model.
    if any(keep(r) for r in clinical70.catalog(dx, site)):
        return [], "not_tested"
    return [], "filtered"


def _groups(rows):
    return {(r["level"], r["label"]) for r in rows}


def _direction(r):
    if r["q"] is None or r["q"] >= 0.05:
        return 0
    return (r["effect"] > 0) - (r["effect"] < 0)


def _project(r):
    source, _, code = r["project"].partition("/")
    return code if source == "GEO" else source + " " + code[:8]


def _donors(rows, t):
    if len(rows) <= 2:

        def sample(r):
            detail = (
                (_project(r) + " · " + r["case"] + " vs " + r["ref"])
                if r["category"] != "control"
                else _project(r)
            )
            if len(rows) > 1 and len(_groups(rows)) > 1:
                detail += " · " + t(POPULATIONS.get(r["label"], r["label"]), r["label"])
            if r["paired"]:
                return detail + t(
                    f" 有 {r['n_donors']} 名配对供者", f" has {r['n_donors']} paired donors"
                )
            return detail + t(
                f" 第一组 {r['n_case']} 人，参照组 {r['n_ref']} 人",
                f" has {r['n_case']} in group 1 and {r['n_ref']} in the reference group",
            )

        return t("，", ", ").join(sample(r) for r in rows)

    def span(rs, key):
        lo, hi = min(r[key] for r in rs), max(r[key] for r in rs)
        return str(lo) if lo == hi else f"{lo}–{hi}"

    paired = [r for r in rows if r["paired"]]
    other = [r for r in rows if not r["paired"]]
    result = []
    if paired:
        n = span(paired, "n_donors")
        result.append(
            t(
                f"{len(paired)} 个配对模型每个含 {n} 名供者",
                f"{len(paired)} paired models with {n} donors per model",
            )
        )
    if other:
        n1, n2 = span(other, "n_case"), span(other, "n_ref")
        result.append(
            t(
                f"{len(other)} 个独立组模型的第一组各 {n1} 人，参照组各 {n2} 人",
                f"{len(other)} unpaired models with {n1} donors in group 1 and {n2} in the reference group per model",
            )
        )
    return t("，", ", ").join(result)


def _focus(groups, paired, signs, coverage, donors):
    """Round-robin evidence on each side. Every key comes from the visible rows."""
    picks = []
    for rows in groups:

        def priority(r):
            shared = (r["level"], r["label"]) in paired
            hot = _direction(r) in signs
            if donors:
                return (-r["n_donors"], r["q"])
            if coverage:
                return (not shared, r["q"])
            return (not hot, not shared, r["q"])

        choices = sorted(rows, key=priority)
        chosen = []
        for k in (0, 1):
            for r in choices:
                if r in chosen:
                    continue
                if not k and any(r["label"] == s["label"] for s in chosen):
                    continue
                chosen.append(r)
                if len(chosen) == 4:
                    break
            if len(chosen) == 4:
                break
        # If only one population is shared, show its estimates from both settings.
        if len(paired) == 1 and not donors:
            match = next((r for r in choices if (r["level"], r["label"]) in paired), None)
            if match and match not in chosen[:2]:
                chosen = [chosen[0], match] + [r for r in chosen[1:] if r != match]
        picks.append(chosen)
    return [rows[i]["key"] for i in range(4) for rows in picks if len(rows) > i][:4]


def summarize(question, view):
    """Summarize the selected gene's donor results, without fitting or pooling models."""
    if OTHER.search(question) or MISMATCH.search(question):
        return None
    zh = bool(re.search("[\u4e00-\u9fff]", question))

    def t(cn, en):
        return cn if zh else en

    def sentence(s):
        return s + t("。", ".")

    def label(key):
        return t(POPULATIONS.get(key[1], key[1]), key[1])

    def names(labels, limit=4):
        values = sorted(labels, key=lambda k: (k[0] == "all", k[0] != "class", k[1]))
        text = t("、", ", ").join(label(k) for k in values[:limit])
        if len(values) > limit:
            text += t(f"等 {len(values)} 项", f" and {len(values) - limit} more")
        return text

    gene = view["gene"].upper()
    up, down = bool(UP.search(question)), bool(DOWN.search(question))
    signs = [1] if up and not down else [-1] if down and not up else [1, -1]
    donors = bool(DONORS.search(question))
    stats = bool(STAT.search(question)) and not donors
    coverage = bool(TESTED.search(question)) and not (
        donors or up or down or SIGNAL.search(question)
    )
    heads = [_name(view[k.lower()], view["site" + k], zh) for k in "AB"]
    (a, sa), (b, sb) = [_read(view, k) for k in "AB"]
    rows = a + b
    both = _groups(a) & _groups(b)
    common = {s for s in both if s[0] != "all"}
    chosen = _focus([a, b], common, signs, coverage, donors)
    texts = []
    tip = ""

    def finish():
        return dict(answer=t("", " ").join(texts), next=tip, rows=rows, focus=chosen)

    def add(s):
        texts.append(sentence(s))

    missing = {
        "no_model": t("没有对应供者模型", "no donor model for this disease and tissue"),
        "not_tested": t(f"有匹配模型，但未检验 {gene}", f"matching models did not test {gene}"),
        "filtered": t("该筛选条件下没有对应模型", "no model matches the selected filters"),
    }

    def describe(label, text):
        add(label + t("，", " · ") + text)

    present = [(heads[i], group) for i, group in enumerate((a, b)) if group]
    unavailable = [(heads[i], s) for i, s in enumerate((sa, sb)) if s != "ok"]
    selected = view.get("pop70", "")
    direct = bool(DIRECT.search(question))
    if direct:
        if view["category"] == "control" or (
            rows and all(r["category"] == "control" for r in rows)
        ):
            add(
                t(
                    "两组分别与各自研究的对照比较，不能据此推断两组间有显著差异",
                    "This view compares each group with its own study controls and does not directly test differences between the two groups",
                )
            )
        else:
            add(
                t(
                    "每个模型使用原研究指定的参照组，不能据此推断两边估计值之间有显著差异",
                    "Each model uses its own study reference and does not directly test differences between the two estimates",
                )
            )
    if selected and donors and present:
        context = t(POPULATIONS.get(selected, selected), selected)
        texts.append(f"{gene} · {context} · ")
    if stats and present:
        add(
            t(
                f"原始 P 只针对 {gene} 这一次检验。图中用各模型内所有受检基因的 BH 校正值 q < 0.05 判定显著性",
                f"The raw P value tests {gene} alone. The plot uses BH q < 0.05 after adjustment across all genes tested in each model",
            )
        )
        examples = []
        for title, group in present:
            raw = [r for r in group if r["p"] is not None and r["p"] < 0.05]
            passed = [r for r in group if r["q"] is not None and r["q"] < 0.05]
            lost = sorted(
                (r for r in raw if r["q"] is not None and r["q"] >= 0.05), key=lambda r: r["p"]
            )
            examples.extend(r["key"] for r in lost[:1] + passed[:1])
            describe(
                title,
                t(
                    f"{len(raw)}/{len(group)} 个模型的原始 P < 0.05，校正后有 {len(passed)}/{len(group)} 个模型达到阈值",
                    f"{len(raw)}/{len(group)} models had raw P < 0.05 and {len(passed)}/{len(group)} met the adjusted threshold",
                ),
            )
        chosen = list(dict.fromkeys(examples + chosen))[:4]
        if any(r["p"] < 0.05 <= r["q"] for r in rows if r["p"] is not None and r["q"] is not None):
            tip = t(
                "查看原始 P < 0.05 但 BH q ≥ 0.05 的模型及其效应量和置信区间。",
                "Inspect the effects and confidence intervals for models with raw P < 0.05 but BH q ≥ 0.05.",
            )
    elif donors:
        if rows and re.search(
            "配对|同一|paired|same (?:people|subjects|patients|donors)", question, re.I
        ):
            if all(r["paired"] for r in rows):
                add(
                    t(
                        "所有可见模型均使用同一供者的配对数据",
                        "All displayed models use paired observations from the same donors",
                    )
                )
            elif not any(r["paired"] for r in rows):
                add(
                    t(
                        "所有可见模型均比较两组独立供者",
                        "All displayed models compare independent donor groups",
                    )
                )
            else:
                add(
                    t(
                        "图中既有同一供者配对，也有独立供者比较",
                        "The view combines paired and independent donor comparisons",
                    )
                )
        for title, group in present:
            describe(title, _donors(group, t))
        if len(rows) > 1:
            tip = t(
                "同一供者可能进入多个模型，各模型人数不能直接相加。",
                "Donors may overlap across models. Counts cannot be added across models.",
            )
    elif coverage:
        if not unavailable:
            if common:
                if len(common) == 1:
                    add(
                        t(
                            f"两边都检验了 {gene} 的细胞群只有{names(common)}",
                            f"The only population tested for {gene} in both settings was {names(common)}",
                        )
                    )
                else:
                    add(
                        t(
                            f"两边都检验了 {gene} 的细胞群共 {len(common)} 个，包括{names(common)}",
                            f"{gene} was tested in {len(common)} shared cell populations, including {names(common)}",
                        )
                    )
            elif both:
                add(
                    t(
                        f"两边共同检验 {gene} 的只有总体模型，未提供共同细胞群的分层检验",
                        f"Only pooled models tested {gene} on both sides. No specific cell population was tested in both",
                    )
                )
            else:
                add(
                    t(
                        f"当前两边检验 {gene} 的细胞群没有交集",
                        f"No cell population was tested for {gene} on both sides",
                    )
                )
        for title, group in present:
            measured = {k for k in _groups(group) if k[0] != "all"}
            if measured:
                describe(
                    title,
                    t(
                        f"{len(group)} 个模型，覆盖 {len(measured)} 个细胞群",
                        f"{len(group)} model"
                        + ("s" if len(group) > 1 else "")
                        + f" covering {len(measured)} cell population"
                        + ("s" if len(measured) > 1 else ""),
                    ),
                )
            else:
                describe(
                    title,
                    t(
                        f"{len(group)} 个总体模型",
                        f"{len(group)} pooled model" + ("s" if len(group) > 1 else ""),
                    ),
                )
    elif rows:
        categories = {r["category"] for r in rows}
        control = categories == {"control"}
        directions = {1: t("升高", "higher"), -1: t("降低", "lower")}
        sig = lambda group, d: {(r["level"], r["label"]) for r in group if _direction(r) == d}
        overlapping = {d: sig(a, d) & sig(b, d) & common for d in (1, -1)}
        change = {
            1: t("升高", "increase"),
            -1: t("降低", "decrease"),
            0: t("同向变化", "change in the same direction"),
        }[signs[0] if len(signs) == 1 else 0]
        if direct:
            add(
                t(
                    f"各模型内 {gene} 表达差异以 BH q < 0.05 判断",
                    f"Within each model, {gene} is assessed at BH q < 0.05",
                )
            )
        elif control and common:
            if any(overlapping[d] for d in signs):
                for d in signs:
                    if overlapping[d]:
                        populations = names(overlapping[d])
                        add(
                            t(
                                f"{populations}中的 {gene} 在两组中均较各自研究对照{directions[d]}（每组至少一个模型的 BH q < 0.05）",
                                f"In {populations}, {gene} was {directions[d]} than study controls in at least one model on each side (within-model BH q < 0.05)",
                            )
                        )
            else:
                matched = (
                    names(common)
                    if len(common) <= 2
                    else t(
                        f"{len(common)} 个共同检测的细胞群",
                        f"{len(common)} shared cell populations",
                    )
                )
                desc = change
                opposite = (sig(a, 1) & sig(b, -1) | sig(a, -1) & sig(b, 1)) & common
                if opposite and len(signs) == 2:
                    add(
                        t(
                            f"{names(opposite)}中的 {gene} 在两边各有模型达到显著性，但相对各自研究对照的方向相反（模型内 BH q < 0.05）",
                            f"In {names(opposite)}, {gene} differed from study controls in opposite directions in at least one model per setting (within-model BH q < 0.05)",
                        )
                    )
                else:
                    if selected:
                        add(
                            t(
                                f"在{matched}中，未见 {gene} 在两组中均较各自对照显著{desc}（模型内 BH q < 0.05）",
                                f"In {matched}, {gene} did not show a significant {desc} relative to controls in both settings (within-model BH q < 0.05)",
                            )
                        )
                    elif len(common) == 1:
                        add(
                            t(
                                f"共同检验的细胞群只有{matched}。与各自对照相比，未见 {gene} 在两组中均显著{desc}（模型内 BH q < 0.05）",
                                f"Only one population was tested in both settings ({matched}). It did not show a significant {desc} in {gene} relative to controls in both settings (within-model BH q < 0.05)",
                            )
                        )
                    else:
                        add(
                            t(
                                f"共同检验的 {len(common)} 个细胞群中，未见 {gene} 相对各自对照均显著{desc}的细胞群（模型内 BH q < 0.05）",
                                f"None of the {len(common)} shared populations showed a significant {desc} in {gene} relative to controls in both settings (within-model BH q < 0.05)",
                            )
                        )
        elif control:
            if not unavailable and not both:
                add(
                    t(
                        f"两边检验 {gene} 的细胞群不同，无法判断同一细胞群是否共同变化",
                        f"Different cell populations were tested for {gene}. No population can be compared across both settings",
                    )
                )
            if both == {("all", "All named profiles")} and view["level"] == "all":
                if any(sig(a, d) & sig(b, d) for d in signs):
                    sign = next(d for d in signs if sig(a, d) & sig(b, d))
                    add(
                        t(
                            f"总体 {gene} 表达在两组中均有模型显示较各自对照{directions[sign]}（模型内 BH q < 0.05）",
                            f"Pooled {gene} expression was {directions[sign]} than study controls in at least one model on each side (within-model BH q < 0.05)",
                        )
                    )
                else:
                    add(
                        t(
                            f"总体 {gene} 表达未显示两组均显著的{change}（各自对照，模型内 BH q < 0.05）",
                            f"Pooled {gene} expression did not show a significant {change} relative to controls in both settings (within-model BH q < 0.05)",
                        )
                    )
            else:
                add(
                    t(
                        f"{gene} 相对各研究对照的变化以模型内 BH q < 0.05 判断",
                        f"{gene} was evaluated against each study’s controls at within-model BH q < 0.05",
                    )
                )
        else:
            if categories == {"treatment"} and all(r["paired"] for r in rows):
                add(
                    t(
                        f"{gene} 的治疗后变化均以同一供者的治疗前表达为基线（模型内 BH q < 0.05）",
                        f"Each model compares post-treatment {gene} with the same donors at baseline (within-model BH q < 0.05)",
                    )
                )
            else:
                add(
                    t(
                        f"各模型比较 {gene} 在第一组与原参照组的表达（模型内 BH q < 0.05），不合并不同参照或时间点",
                        f"Each model compares {gene} in group 1 with its own reference (within-model BH q < 0.05). Different references and time points are kept separate",
                    )
                )
        for title, group in present:
            counts = Counter((r["level"], r["label"]) for r in group)
            parts = []
            for d in signs:
                hits = [r for r in group if _direction(r) == d]
                if not hits:
                    continue
                if control:
                    hitlabels = Counter((r["level"], r["label"]) for r in hits)
                    shortlist = list(hitlabels)[:4]
                    cells = t("、", ", ").join(
                        label(k) + f" ({hitlabels[k]}/{counts[k]})" for k in shortlist
                    )
                    if len(hitlabels) > 4:
                        cells += t(f"等 {len(hitlabels)} 项", f" and {len(hitlabels) - 4} more")
                    if len(counts) == 1:
                        single = label(next(iter(counts)))
                        parts.append(
                            t(
                                f"{single}在 {len(hits)}/{len(group)} 个模型中{directions[d]}",
                                f"{directions[d]} in {single} in {len(hits)}/{len(group)} model"
                                + ("s" if len(group) > 1 else ""),
                            )
                        )
                    else:
                        parts.append(
                            t(
                                f"{len(hits)}/{len(group)} 个模型{directions[d]}，涉及{cells}",
                                f"{directions[d]} in {len(hits)}/{len(group)} models including {cells}",
                            )
                        )
                else:
                    arms = list(dict.fromkeys(r["case"] + " vs " + r["ref"] for r in hits))
                    example = (
                        arms[0]
                        if len(arms) == 1
                        else t(
                            f"涉及 {len(arms)} 种分组", f"{len(arms)} different group comparisons"
                        )
                    )
                    parts.append(
                        t(
                            f"{len(hits)}/{len(group)} 个模型{directions[d]}（{example}）",
                            f"{directions[d]} in {len(hits)}/{len(group)} models ({example})",
                        )
                    )
            if not parts:
                d = {
                    1: t("升高", "increase"),
                    -1: t("降低", "decrease"),
                    0: t("变化", "difference"),
                }[signs[0] if len(signs) == 1 else 0]
                parts.append(
                    t(
                        f"{len(group)} 个模型未见显著{d}",
                        f"no significant {d} in {len(group)} model"
                        + ("s" if len(group) > 1 else ""),
                    )
                )
            describe(title, t("，", ", ").join(parts))
        if not control:
            if len(categories) > 1:
                tip = t(
                    "建议将比较限定为同一类型，逐项核对原始分组。",
                    "Select one comparison type and check the original study arms.",
                )
            else:
                tip = t(
                    "查看原始比较中的参照组和时间点。",
                    "Check the references and time points in the original contrasts.",
                )
        elif any(sig(group, 1) & sig(group, -1) for group in (a, b)):
            tip = t(
                "同一细胞群在不同模型中存在相反的显著方向，请逐项查看原始比较。",
                "Some populations show opposite significant directions across models. Inspect individual comparisons.",
            )
        elif len(common) == 1 and not selected and _groups(a) != _groups(b):
            tip = t(
                f"筛选{names(common)}可查看各模型的效应量和置信区间。其他细胞群缺少一侧的检验。",
                f"Select {names(common)} to compare the estimates and intervals. Other cell populations lack a test on one side.",
            )
    for title, status in unavailable:
        pop = t(POPULATIONS.get(selected, selected), selected) if selected and not donors else ""
        describe(title, (pop + " · " if pop else "") + missing[status])
    if unavailable:
        tip = t(
            "缺少对应检验不能解释为表达无差异。",
            "An unavailable test does not establish equal expression.",
        )
    return finish()
