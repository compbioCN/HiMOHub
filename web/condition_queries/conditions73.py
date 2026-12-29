"""Distinguish group membership from donor comparisons, with source labels kept verbatim."""

import re
from group73 import counts as group_counts


def has(s, expr):
    return bool(re.search(expr, s, re.I))


def contains(s, term):
    return has(s, r"(?<![a-z0-9])" + re.escape(term) + r"(?![a-z0-9])")


def visits(q):
    return list(
        dict.fromkeys(
            t.upper() for t in re.findall(r"(?<![a-z0-9])(?:D\d+|M\d+|W\d+)(?![a-z0-9])", q, re.I)
        )
    )


def named_groups(a, i, q):
    found = []
    for key in ("r_diagnosis", "dx46", "disease"):
        for group in a.svc.registry[i]["fields"].get(key, {}).get("labels", []):
            if contains(q, group):
                found.append(group)
    for alias, term in [
        ("特应性皮炎", "Atopic dermatitis"),
        ("结节性痒疹", "Prurigo nodularis"),
        ("乳糜泻", "Coeliac"),
        ("健康对照", "Healthy control"),
    ]:
        if alias in q:
            found.append(term)
    return {
        s
        for s in found
        if not any(
            s.casefold() in other.casefold() and other.casefold() != s.casefold() for other in found
        )
    }


def by_group(q):
    return has(
        q,
        r"各[个组类病]|每[个组种]|哪几组|分组|组别|组分|组各|分别有|各有|病例和|几组|不同组|疾病|诊断|病种|哪些病|访视|时点|时间点|性别|严重|分级|marsh|per group|by (?:group|disease|sex|diagnosis|visit)|groups|each (?:arm|visit|group)|visit|time point|diseases?|diagnos|severity|baseline|基线",
    ) or bool(visits(q))


def composition(a, i, k, j, q):
    fields = a.svc.registry[i]["fields"]
    if has(q, r"Marsh|分级|严重|severity"):
        priority = ["r_severity", "r_stage"]
    elif has(q, r"性别|gender|\bsex\b"):
        priority = ["sex"]
    elif has(q, r"访视|时间|治疗前后|visit|time point|Base|基线") or visits(q):
        priority = ["r_visit", "visit46"]
    elif has(q, r"诊断|疾病|病种|病人|disease|diagnos"):
        priority = ["r_diagnosis", "dx46", "disease"]
    elif has(q, r"治疗|用药|treatment|drug"):
        priority = ["r_treatment", "r_therapy", "treatment"]
    else:
        priority = [
            "r_diagnosis",
            "dx46",
            "r_visit",
            "visit46",
            "r_treatment",
            "r_therapy",
            "disease",
            "reference",
        ]
    for by in priority:
        desc = fields.get(by)
        if (
            not desc
            or desc["role"] not in ("clinical", "site", "demographic")
            or not 2 <= len(desc["labels"]) <= 30
        ):
            continue
        d = group_counts(i, k, j, by)
        if any(r["n"] for r in d["rows"]):
            return by, d
    return "", None


def grouping(a, i, k, j, q, base, unit, record, finish, t, n):
    key, data = composition(a, i, k, j, q)
    if not data:
        return finish(
            t(
                "当前人群没有所问分组的计数表。",
                "The requested group breakdown is unavailable for this selection.",
            )
        )
    assert sum(r["n"] for r in data["rows"]) + data["omitted"] == n
    donor = has(
        q,
        r"供[者体]|病人|患者|病例数|人数|多少人|几人|几位|donors?|patients?|individuals?|participants?",
    )
    sample = has(q, r"样本|样品|samples?")
    points = has(q, r"细胞数|个细胞|条表达谱|条记录|how many (?:cells|profiles|nuclei)")
    codes = visits(q)
    if has(q, r"\bBase(?:line)?\b|基线"):
        codes.append("BASE")
    rows = data["rows"]
    wanted = named_groups(a, i, q)
    if wanted and key in ("r_diagnosis", "dx46", "disease"):
        subset = [r for r in rows if r["label"].casefold() in {s.casefold() for s in wanted}]
        if subset:
            rows = subset
    if codes:
        found = [r for r in rows if r["label"].upper() in codes]
        if len(found) != len(set(codes)):
            return finish(
                t("该项目没有匹配所问访视的分组。", "No group matches the requested visit.")
            )
        rows = found
    lines = []
    groups = []
    for r in rows:
        parts = []
        if not donor and not sample or points:
            parts.append(f"{r['n']:,} " + unit)
        for wanted, dimension, what in [
            (donor, "donor", t("名供者", "donors")),
            (sample, "sample", t("份样本", "samples")),
        ]:
            if not wanted:
                continue
            value = r[dimension + "s"]
            text = (
                f"{value:,} {what}"
                if value
                else t("无可关联的" + what[1:] + "编号", "no linked " + what)
            )
            if value and r[dimension + "_profiles"] != r["n"]:
                text += t(
                    f"（仅关联 {r[dimension + '_profiles']:,}/{r['n']:,}）",
                    f" ({r[dimension + '_profiles']:,}/{r['n']:,} linked)",
                )
            parts.append(text)
        line = " · ".join(parts)
        lines.append(r["label"] + " " + line)
        groups.append(
            dict(
                grouping=key,
                category=r["label"],
                category_n=r["n"],
                category_donors=r["donors"],
                category_samples=r["samples"],
                category_donor_profiles=r["donor_profiles"],
                category_sample_profiles=r["sample_profiles"],
                missing_group=data["omitted"],
                **(
                    {}
                    if codes
                    else dict(
                        shared_donors=data["shared_donors"], shared_samples=data["shared_samples"]
                    )
                ),
            )
        )
        record(r["label"], line, **groups[-1])
    lead = base + " · " + t("，", ", ").join(lines[:8]) + t("。", ".")
    if not codes and len(rows) == len(data["rows"]):
        if data["omitted"]:
            lead += t(
                f"另有 {data['omitted']:,} 条表达谱缺少分组。",
                f" {data['omitted']:,} profiles lack a group label.",
            )
        for show, key, what in [
            (donor, "donors", t("名供者", "donors")),
            (sample, "samples", t("份样本", "samples")),
        ]:
            if show and data["shared_" + key]:
                lead += t(
                    f"跨组去重后共 {data[key]} {what}，其中 {data['shared_' + key]} {what}出现在多组。",
                    f" Across groups, {data[key]} distinct {what} were linked, including {data['shared_' + key]} present in multiple groups.",
                )
    return finish(
        lead, t("完整分组见下载表。", "All groups are in the download.") if len(rows) > 8 else ""
    )


SITE = {
    "Descending Colon": r"降结肠|descending colon",
    "Ascending Colon": r"升结肠|ascending colon",
    "colonic epithelium": r"结肠上皮|colonic epithelium",
    "Terminal Ileum": r"末端回肠|回肠末端|terminal ileum",
    "Rectum": r"直肠|\brectum\b",
    "Sigmoid": r"乙状结肠|sigmoid",
    "Duodenum": r"十二指肠|duoden",
    "Kidney": r"肾脏|肾组织|肾内|\bkidney\b",
    "Skin": r"皮肤|\bskin\b",
    "Lung": r"肺部|肺组织|\blung\b",
    "Blood": r"血液|外周血(?!单)|\bblood\b",
    "PBMC": r"\bpbmcs?\b|外周血单个核",
    "Brain": r"脑组织|\bbrain\b",
    "Liver": r"肝脏|肝组织|\bliver\b",
    "Synovium": r"滑膜|synovium",
    "CSF": r"脑脊液|\bcsf\b",
}


def fits(a, i, k, j, q, plan):
    pool = a.fits(i, k, j)
    # Filter the public catalog before retrieving a gene or limiting the answer.
    sites = [site for site, regex in SITE.items() if has(q, regex)]
    if not any("colon" in x.lower() or x == "Sigmoid" for x in sites) and has(
        q, r"结肠(?!炎)|\bcolon\b"
    ):
        sites.append("Colon")
    if "Terminal Ileum" not in sites and has(q, r"回肠|\bileum\b"):
        sites.append("Ileum")
    if sites:
        pool = [
            m
            for m in pool
            if any(
                site.lower() in (m["site"].lower(), m["tissue"].lower())
                or site == "Blood"
                and m["site"] == "PBMC"
                for site in sites
            )
        ]
    modes = [
        mode
        for mode, rx in [("cell", "scRNA|单细胞测序"), ("nucleus", "snRNA|单核测序")]
        if has(q, rx)
    ]
    if modes:
        pool = [m for m in pool if m["mode"] in modes]
    if has(q, r"配对|\bpaired\b|\bpairs?\b") and not has(q, r"非配对|未配对|unpaired"):
        pool = [m for m in pool if m["paired"]]
    if has(
        q,
        r"治疗后|治疗前后|治疗效果|治疗反应|对治疗|疗效|follow.up|therapy|post.treatment|after treatment|treatment response",
    ):
        pool = [m for m in pool if m["category"] in ("treatment", "followup")]
    labels = {m[h] for m in pool for h in ("case", "ref")}
    wanted = {s for s in labels if contains(q, s)}
    wanted = {
        s for s in wanted if not any(s.lower() in other.lower() and other != s for other in wanted)
    }
    for pattern, label in [
        (r"结节性痒疹", "Prurigo nodularis"),
        (r"特应性皮炎", "Atopic dermatitis"),
        (r"乳糜泻", "Coeliac"),
    ]:
        if has(q, pattern):
            wanted.add(label)
    if has(q, r"健康对照|健康组|\bhealthy (?:controls?|donors?)\b"):
        pool = [m for m in pool if m["category"] == "control" and "healthy" in m["ref"].lower()]
    elif has(q, r"病例.*对照|对照.*病例|患者.*对照|对照.*患者|\bcontrols?\b") or (
        "对照" in q and len(wanted) < 2
    ):
        pool = [m for m in pool if m["category"] == "control"]
    if has(q, "Marsh|分级|严重程度"):
        return []
    if len(wanted) == 1:
        pool = [m for m in pool if wanted.intersection((m["case"], m["ref"]))]
    if len(wanted) == 2:
        pool = [m for m in pool if wanted == {m["case"], m["ref"]}]
    keys = {a.agent.dx[d]["disease_id"] for d in plan["diseases"] if d in a.agent.dx}
    if keys:
        pool = [m for m in pool if {m["dx"], m["ref_dx"]} & keys]
    codes = visits(q)
    if len(codes) > 1 and has(
        q, r"\bvs\b|versus|比较|之间|相比|互比|比[，,？?\s]|差别|between|对比"
    ):
        pool = [m for m in pool if {m["case"].upper(), m["ref"].upper()} == set(codes)]
    elif codes:
        pool = [m for m in pool if {m["case"].upper(), m["ref"].upper()} & set(codes)]
    return pool
