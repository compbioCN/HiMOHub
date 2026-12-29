"""Specific local evidence for cross-disease comparisons and two-gene questions."""

import re, json
from pathlib import Path
from urllib.parse import urlencode
from evidence65 import item, fmt
from evidence68 import _matches_tissue

CONTEXTS = json.loads(Path(__file__).with_name("contexts.json").read_text())


def match(q, rx):
    return bool(re.search(rx, q, re.I))


def is_pair(q, p):
    return len(p["genes"]) == 2 and match(q, r"共表达|相关性|是否相关|相关吗|correlat|co.?express")


def differences(q):
    return match(q, r"区别|不同|差别|差异|相反|differ(?:s|ent|ences?)?\b|opposite|contrast between")


def bulk_requested(q, p):
    return (
        p["diseases"]
        and not (
            p["genes"]
            or p["methyl"]
            or p["spatial"]
            or p["marker"]
            or p["populations"]
            or p["accessions"]
            or p["probes"]
            or p["design"]
        )
        and (
            p["programs"]
            or match(q, "程序|模块|program|signature|共同特征|共性|炎症特征")
            or (
                len(p["diseases"]) == 2
                and differences(q)
                and not match(q, "数据集|样本量|平台|dataset|platform|sample size")
            )
        )
    )


def contrast(contexts, reply, fact, local, t):
    # The two q values refer to separate comparisons with controls.
    # Prefer a shared tissue and rank examples by the larger of the two q values.
    first, second = contexts

    def passing(r):
        return [x for x in r["rows"] if x["q"] < 0.05 and x["direction"] in (1, -1)]

    pairs = [
        (a, b)
        for a in passing(first)
        for b in passing(second)
        if a["name"] == b["name"] and a["direction"] != b["direction"]
    ]
    if not pairs:
        return
    pairs.sort(
        key=lambda pair: (
            pair[0]["site"] != pair[1]["site"],
            max(x["q"] for x in pair),
            pair[0]["name"],
        )
    )
    names = list(dict.fromkeys(a["name"] for a, b in pairs))
    a, b = pairs[0]
    title = local(a["name"])

    def change(x):
        return t("升高", "higher") if x["direction"] == 1 else t("降低", "lower")

    def site(x):
        name = local(x["site"]).replace("_", " ")
        if x["site"] not in ("PBMC", "Blood", "Sputum"):
            name += t("组织", "")
        return name

    n = len(names)
    zh = f"与各自对照相比，{title}在{first['title']}{site(a)}中{change(a)}，在{second['title']}{site(b)}中{change(b)}。"
    en = f"Relative to the respective controls, {title} was {change(a)} in {a['setting']} and {change(b)} in {b['setting']}."
    if n > 1:
        same = all(x["site"] == a["site"] and y["site"] == b["site"] for x, y in pairs)
        scope = (
            t("在这两种样本中", "in these samples")
            if same
            else t("汇总各组织的结果后，", "across the tissues examined")
        )
        zh += f"{scope}共有 {n} 个程序变化方向相反（两组各自与对照比较，q 均 < 0.05）。"
        en += f" In total, {n} programs showed opposite changes {scope} (both q < 0.05)."
    url = "/replication?" + urlencode(dict(tab="catalog", program=a["name"]))
    facts = [
        fact(
            r,
            f"{title} · {change(x)} · q = {fmt(x['q'])}",
            t(r["title"] + " · " + site(x), x["setting"]),
            url,
        )
        for r, x in zip(contexts, (a, b))
    ]
    return reply(
        t(zh, en),
        facts,
        t(
            "在相同组织和细胞类型中复查，区分疾病差异与取材部位的影响。",
            "Compare matched tissues and cell types to separate disease and sampling effects.",
        ),
        more=names if n > 1 else (),
    )


def extra(a, q, p):
    zh = p["zh"]
    if is_pair(q, p) and not p["spatial"]:
        if p.fine or len(p["populations"]) > 1:
            return
        lin = next(iter(p["populations"]), "")
        for d, _, sc in a.scopes(p):
            studies = a._sc(p, sc)
            if not studies:
                continue
            gene = ",".join(p["genes"])
            field = d.get("disease" if zh else "label", "")
            if p["accessions"]:
                for study in studies[:2]:
                    i = study["sc"]
                    kw = dict(id=str(i), gene=gene, group="lineage")
                    result = a.b.pair(kw)
                    for j, r in enumerate(result["rows"]):
                        if j == 0 and lin or j > 0 and r["population"] != lin:
                            continue
                        title = study["project"].split("/")[-1] + " · " + r["population"]
                        url = "/study?" + urlencode(dict(kw, tab="pair", index=j))
                        yield item(
                            "Coexpression",
                            title,
                            f"n = {r['measured']:,} · Pearson r = {fmt(r['r'])}",
                            url,
                            r=r["r"],
                            n=r["measured"],
                            unit="profiles",
                        )
            else:
                kw = dict(gene=gene, lineage=lin, dx=d.get("disease_id", ""))
                if p.tissues:
                    kw["ids"] = ",".join(str(x["sc"]) for x in studies)
                url = "/gene?" + urlencode(dict(kw, view="corr"))
                rows = a.b.corr(kw)["rows"]
                if not rows:
                    continue
                row = rows[0]
                tag = " · ".join(filter(None, [field, ", ".join(p.tissues), lin or "All profiles"]))
                yield item(
                    "Coexpression",
                    tag,
                    f"n = {row['projects']} · Pearson r = {fmt(row['r'])}",
                    url,
                    r=row["r"],
                    n=row["projects"],
                    unit="projects",
                )
        return
    if not bulk_requested(q, p):
        return
    for k in p["diseases"]:
        d = a.dx[k]
        rows = [
            x
            for x in CONTEXTS
            if x["dx"] == d["disease_id"]
            and (not p["programs"] or x["name"] in p["programs"])
            and _matches_tissue(p, x["site"])
            and x["q"] is not None
        ]
        if not rows:
            continue
        rows.sort(key=lambda x: x["q"])
        name = d["disease" if zh else "label"]
        up = list(dict.fromkeys(x["name"] for x in rows if x["q"] < 0.05 and x["direction"] == 1))
        msg = (
            f"{len(up)} 个程序在至少一种组织中升高"
            if zh
            else f"{len(up)} programs higher in at least one tissue"
        ) + " · q < 0.05"
        yield item("Bulk RNA contexts", name, msg, "/classic#findings", key=k, hits=up, rows=rows)


def specific(q, p, kinds, reply, fact, local, t, join, loc):
    zh = p["zh"]
    genes = p["genes"]
    cats = kinds["Catalogue"]
    studies = kinds["Study"]
    if is_pair(q, p) and not p["spatial"]:
        rows = kinds["Coexpression"]
        out = []
        for r in rows:
            x = r["r"]
            if x is None:
                continue
            units = (
                t("个项目的平均表达量", "project means")
                if r["unit"] == "projects"
                else t("条表达谱", "profiles")
            )
            out.append(
                t(
                    f"{local(r['title'])}中，按 {r['n']:,} {units}计算，{genes[0]} 与 {genes[1]} 的 Pearson 相关系数为 {x:.2f}。",
                    f"In {r['title']}, Pearson r for {genes[0]} and {genes[1]} was {x:.2f} across {r['n']:,} {units}.",
                )
            )
        if out:
            return reply(
                " ".join(out),
                map(fact, rows),
                t(
                    "按细胞类型分层复核，排除细胞比例变化的影响。",
                    "Check the correlation within lineages to assess the influence of cellular composition.",
                ),
            )
        return reply(
            t(
                "这一范围内无法估计两基因的相关性。请选择单个项目和细胞大类。",
                "Select one study and a broad cell type to estimate this gene pair’s correlation.",
            ),
            map(fact, cats),
        )
    contexts = kinds["Bulk RNA contexts"]
    if contexts:
        selected = p["programs"]
        if len(contexts) == len(p["diseases"]) == 2 and differences(q):
            comparison = contrast(contexts, reply, fact, local, t)
            if comparison:
                return comparison
        hits = set.intersection(*(set(r["hits"]) for r in contexts))
        names = [n for n in contexts[0]["hits"] if n in hits]
        facts = []
        missing = len(contexts) < len(p["diseases"])
        details = []
        for r in contexts:
            samples = (
                [
                    x
                    for x in r["rows"]
                    if x["name"] == names[0] and x["q"] < 0.05 and x["direction"] == 1
                ]
                if hits
                else r["rows"]
            )
            first = samples[0]
            text = " · ".join([first["setting"], local(first["name"]), f"q = {fmt(first['q'])}"])
            facts.append(fact(r, text))
            if selected:
                up = join(
                    local(x["site"]) for x in r["rows"] if x["q"] < 0.05 and x["direction"] == 1
                )
                down = join(
                    local(x["site"]) for x in r["rows"] if x["q"] < 0.05 and x["direction"] == -1
                )
                signs = join(
                    filter(
                        None,
                        [
                            up + t("升高", " higher") if up else "",
                            down + t("降低", " lower") if down else "",
                        ],
                    )
                )
                details.append(
                    r["title"]
                    + (
                        t("组在", " showed ") + signs
                        if signs
                        else t("组在所检组织中均未通过校正", " had no tissue passing correction")
                    )
                )
        if len(selected) == 1:
            msg = (
                t(
                    f"{local(selected[0])}程序与各自对照相比，",
                    "In bulk RNA comparisons with study controls, "
                    + selected[0].lower()
                    + " showed the following pattern. ",
                )
                + t("，", " and ").join(details)
                + t("。", ".")
            )
        elif not missing:
            title = join(local(n) for n in names[:3])
            if len(contexts) == 1:
                msg = t(
                    f"{loc}的组织转录组中，有 {len(hits)} 个程序在至少一种组织中较对照升高",
                    f"In {loc}, {len(hits)} programs were higher than controls in at least one bulk tissue",
                )
            else:
                msg = (
                    t(
                        f"{loc}的组织转录组中，有 {len(hits)} 个程序在各病种中均较各自对照升高",
                        f"{len(hits)} programs were elevated relative to controls in each of {loc}",
                    )
                    if hits
                    else t(
                        f"在{loc}的组织转录组比较中，未检出各病种均较对照升高的程序",
                        f"No program met the threshold for a shared increase across {loc}",
                    )
                )
            msg += (
                t("（q < 0.05）", " (q < 0.05)")
                + (t("，包括", ", including ") + title if title else "")
                + t("。", ".")
            )
            if len(contexts) == 2 and differences(q):
                msg = (
                    t(
                        "两病中未发现方向相反且均通过校正的程序。",
                        "No program passed correction in opposite directions in the two diseases. ",
                    )
                    + msg
                )
        else:
            msg = t(
                "只有部分病种有对应的组织转录组比较，无法确定共同升高的程序。",
                "Bulk comparisons cover only some of these diseases, so a shared increase cannot be established.",
            )
        return reply(
            msg,
            facts,
            t(
                "按同一取材部位复查，再用单细胞数据定位相关谱系。",
                "Match tissues across studies, then check which lineages contribute to the signal.",
            ),
            more=names if len(names) > 3 and not missing else (),
        )
    if bulk_requested(q, p) and not match(q, "血液|blood|gut"):
        return reply(
            t(
                "所选疾病和组织没有对应的程序比较，可从相关项目查看表达矩阵。",
                "No program contrast matched this disease and tissue. Inspect the expression matrices in the study catalogue.",
            ),
            map(fact, cats),
        )
    if studies and p["accessions"] and not genes and not p["probes"]:
        a = studies[0]
        k = a["title"].split(" · ")[0].split("/")[-1]
        k = k[:8] if len(k) == 36 else k
        sub = p.fine
        rows = (
            a.get("selected_populations")
            if p["populations"]
            else a.get("leader_subtype" if sub else "leader_lineage")
        )
        if rows and (
            not kinds["Markers"]
            and p["marker"]
            or match(
                q,
                "最多|占比|比例|有哪些细胞|多少.*细胞|most abundant|most common|dominant|largest|composition|how many cells|which cell types",
            )
        ):
            x = rows[0]
            label = local(x["label"])
            count = x["n"]
            n = a["profiles"]
            msg = t(
                f"{k} 的 {n:,} 条表达谱中，{label}占 {count / n:.1%}（{count:,} 条）。",
                f"{label} account for {count / n:.1%} of {k} profiles ({count:,} of {n:,}).",
            )
            if count > 0 and count / n < 0.001:
                msg = t(
                    f"{k} 的 {n:,} 条表达谱中，{label}只有 {count:,} 条。",
                    f"{k} has {count:,} of {n:,} profiles assigned to {label}.",
                )
            if p["marker"]:
                msg += t(
                    "该群没有可用的标记排名。",
                    " This study has no marker ranking for that population.",
                )
            text = join(local(x["label"]) + f" ({x['n']:,})" for x in rows[:4])
            return reply(
                msg,
                [
                    fact(
                        a,
                        text,
                        k,
                        a["url"] + "&tab=composition&group=" + ("subtype" if sub else "lineage"),
                    )
                ],
            )
    if (
        cats
        and p["diseases"]
        and not genes
        and not p["accessions"]
        and match(q, "多少.*细胞|细胞.*多少|多少.*表达谱|how many (?:cells|profiles)")
        and not p["populations"]
    ):
        msg = " ".join(
            t(
                f"{r['title']}的 {r['sc']} 个图谱项目共有 {r['profiles']:,} 条细胞和细胞核表达谱。",
                f"{r['title']} includes {r['profiles']:,} profiles across {r['sc']} atlas studies.",
            )
            for r in cats
        )
        return reply(msg, map(fact, cats))
