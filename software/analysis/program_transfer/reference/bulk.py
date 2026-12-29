from base import *

G = list(rd(U / "atlas/contrasts.tsv"))
ci = {r["idx"]: r for r in G}
uu = list(rd(U / "atlas/units.tsv.gz"))


def prep():
    grp = defaultdict(list)
    for r in uu:
        grp[(ci[r["idx"]]["project"], r["sample_hash"])].append((r["idx"], r["arm"]))
    prs = {pr for pr, _ in grp}
    c = db(T.parent / "source_registry.sqlite")
    got = {}
    for s in c.execute(
        "select project,sample_id,title,source_name,disease_raw,characteristics_json,group_label from geo_samples"
    ):
        if s["project"] not in prs:
            continue
        k = s["project"], dig(s["sample_id"])
        if k not in grp:
            continue
        got[k] = dict(s)
    return got, grp


LABELS = dict(
    explicit_healthy=("明示健康", "来源文字标签，不保证排除所有共病"),
    source_normal=("来源标注正常", "正常组织或正常表型不代表供者全身健康"),
    source_control=("来源标注对照", "未核实为健康"),
    unresolved=("待核实", "未从指定字段识别对照定义"),
    non_target=("排除目标疾病", "未排除其他疾病"),
    clinical_context=("特定临床或暴露背景", "吸烟、供体组织、手术、症状或其他临床背景需单独解释"),
    mixed=("多种参照标签", "分层审查后解释"),
    local_nonlesion=("非病灶或邻近区域", "不作独立健康参照"),
    therapy_baseline=("基线或干预前", "不作健康参照"),
    other_comparison=("其他临床或实验比较", "按原分组解释，不作健康参照"),
    secondary=("辅助比较", "疾病对照、解剖部位或敏感性分析，不并入主分析"),
)


def match(pattern, t):
    return bool(re.search(pattern, t, re.I))


def labels(r, s):
    g = r["group0"].lower()
    dc = s["disease_raw"] or ""
    title = " ".join([dc, s["title"] or "", s["source_name"] or ""])
    chars = json.loads(s["characteristics_json"] or "[]")
    vals = [x.partition(":")[2] for x in chars if not match("^sample.isolation", x)]
    txt = re.sub("_", " ", " ".join([title] + vals)).lower()
    if any(
        match(r"^smok.*?: *(yes|1$|2-ever|ever|current|former)", x)
        or match(r"^pack.?years?: *[0-9]", x)
        and float(re.findall(r"[0-9.]+", x)[0]) > 0
        for x in chars
    ):
        txt += " smoker"
    if any(match(r"^copd: cont$", x) for x in chars):
        txt += " control"

    strong = match(r"\b(healthy|health controls?|heathy controls?|heathly controls?)\b", txt)
    hc = match(r"\bhc\b", dc) or any(
        match(
            r"^(group|diagnosis|disease|condition|status|phenotype|disease status|disease state): *hc$",
            x.strip(),
        )
        for x in chars
    )
    norm = match(r"\bnormal\b|normal skin|healthy tissue", title) or any(
        match(r": *(normal|normal controls?)(\b|_)", x) for x in chars
    )
    ctrl = match(r"\b(controls?|nc|ctrl|hc)\b|skincontrol", txt)
    if strong or hc:
        tag = "explicit_healthy"
    elif norm:
        tag = "source_normal"
    elif ctrl:
        tag = "source_control"
    else:
        tag = "unresolved"
    if r["design"] == "local":
        return "local_nonlesion", tag
    if r["design"] == "other":
        return (
            "therapy_baseline"
            if match(r"baseline|week 0|day 0|before| pre$|pretreatment", g)
            else "other_comparison"
        ), tag
    if r["design"] == "secondary":
        return "secondary", tag
    if match(
        r"\b(smokers?|surgery|surgical|resection|adjacent|cancer|carcinoma|tumou?r|transplant|sicca|trauma|convalescent|fistul[a-e]|infertile|postmortem|xerostomia|dry eye|autopsy|cadaver|deceased|living donor[s]?|organ donor[s]?|obesity|obese)\b",
        re.sub(
            r"\b(non[- ]?(smokers?|obese|cancer|tumou?r)|never[- ]?smokers?)\b", " ", g + " " + txt
        ),
    ):
        return "clinical_context", tag
    if match(r"^non|without|=0|neurologically normal|disease free", g) or match(
        r"non[- _]?(ibd|allerg|asth|diabet|copd|pss|ss|crohn|failing|endometriosis|cd)|periodontally healthy",
        dc,
    ):
        return "non_target", tag
    return tag, tag


def run():
    got, grp = prep()
    for s in rd(S / "bulk/external_labels.tsv"):
        k = s["project"], dig(s["sample_id"])
        if k in grp and k not in got:
            got[k] = s
    assert set(got) == set(grp), (len(got), len(grp))
    agg = defaultdict(list)
    links = defaultdict(set)
    allrows = []
    for x in uu:
        i = x["idx"]
        r = ci[i]
        h = x["sample_hash"]
        s = got[r["project"], h]
        cl, tag = labels(r, s)
        y = dict(
            x, reference_class=cl if x["arm"] == "control" else "index_group", source_label=tag
        )
        agg[i, x["arm"]].append(y)
        links[h].add(i)
        allrows.append(y)
    save("bulk_units.tsv.gz", allrows)
    models = []
    for i, r in ci.items():
        cs = agg[i, "case"]
        z = agg[i, "control"]
        assert len({x["unit_id"] for x in z}) == int(r["n0"]) and len(
            {x["unit_id"] for x in cs}
        ) == int(r["n1"])
        counts = Counter(x["reference_class"] for x in z)
        c = next(iter(counts)) if len(counts) == 1 else "mixed"
        evidence = ",".join(k + "=" + str(n) for k, n in sorted(counts.items()))
        desc, caution = LABELS[c]
        m = {
            k: r[k]
            for k in [
                "idx",
                "contrast",
                "project",
                "disease_id",
                "n1",
                "n0",
                "group1",
                "group0",
                "design",
                "unit",
                "disease",
                "tissue",
                "compartment",
                "block",
                "role",
            ]
        }
        m.update(
            reference_class=c,
            reference_label=desc,
            evidence=evidence,
            caveat=caution,
            n_samples1=len(cs),
            n_samples0=len(z),
            reference_samples_reused=sum(len(links[x["sample_hash"]]) > 1 for x in z),
            index_healthy_mentions=sum(x["source_label"] == "explicit_healthy" for x in cs),
        )
        models.append(m)
    save("bulk_models.tsv", models)
    print(
        "bulk",
        len(models),
        len(allrows),
        len(links),
        len(got),
        Counter(m["reference_class"] for m in models),
    )
    print(
        "case healthy mentions",
        [
            (r["idx"], r["group1"], r["index_healthy_mentions"])
            for r in models
            if r["design"] == "case_ref" and r["index_healthy_mentions"]
        ],
    )
    print(
        "label health mismatch",
        Counter(
            r["reference_class"]
            for r in models
            if r["group0"] == "healthy" and r["design"] == "case_ref"
        ),
    )


if __name__ == "__main__":
    run()
