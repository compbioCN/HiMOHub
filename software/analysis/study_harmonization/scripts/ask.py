"""Deterministic Chinese evidence routing, offline. No autonomous clinical interpretation."""

import json, re, argparse, sys, sqlite3

if __package__:
    from .query import query, DB
else:
    from query import query, DB
G = r"([A-Za-z][A-Za-z0-9.-]{0,39})"
P = r"((?:GSE|GCST)\d+|E-MTAB-\d+)"


def plan(text):
    if not isinstance(text, str) or len(text) > 240:
        raise ValueError()
    q = re.sub(r"\s+", "", text).rstrip("？?。")

    def match(x):
        return re.fullmatch(x, q, re.I)

    def dx(d):
        with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as c:
            a = {
                re.sub(r"\s+", "", n): i
                for i, n in c.execute("select disease_id,disease from diseases")
            }
        a.update(
            {"类风湿性关节炎": "01.01", "RA": "01.01", "CD": "02.01", "UC": "02.02", "SLE": "01.02"}
        )
        if d not in a:
            raise ValueError()
        return a[d]

    if m := match(G + "在克罗恩病的(?:绒毛底部)?杯状细胞中(?:能复现吗|的复现情况)"):
        return "限定到绒毛底部杯状细胞。分别列出健康和同病未炎症参照，两个分组来自同一研究。", [
            dict(tool=k, gene=m[1], subtype="Goblet cells bottom villus")
            for k in ("ibd", "sensitivity")
        ]
    if m := match(G + "(?:在新队列中能复现吗|有哪些跨系统证据|的跨系统证据)"):
        return "前期单细胞代表研究及新增 bulk 的定向检验分别报告。各病种方向可以不一致。", [
            dict(tool=k, gene=m[1]) for k in ("shared", "transfer", "transfer_source")
        ]
    if m := match(G + "在(.+?)中?的(?:表达|证据)"):
        return "这里列出所有检测层，含不显著结果。表达与细胞占比分列，先核对单位和对照组。", [
            dict(tool="gene", gene=m[1], disease=dx(m[2]))
        ]
    if m := match(G + "的(共定位|遗传证据|跨病种证据|蛋白关联|优先级)"):
        return "邻近变异只作位置线索，共定位概率和蛋白关联均不能证明因果。", [
            dict(tool=k, gene=m[1])
            for k in {
                "共定位": ["coloc"],
                "遗传证据": ["coloc", "gwas", "pqtl"],
                "跨病种证据": ["context"],
                "蛋白关联": ["protein_flow"],
                "优先级": ["priority"],
            }[m[2]]
        ]
    if m := match(P + "的(细胞比例|抗体结果|安慰剂对照|空间邻域|比较|登记信息|细胞程序|来源分组)"):
        return "同一来源内的对比可能共享供者。请核对配对关系和各组人数。", [
            dict(
                tool={
                    "细胞比例": "composition",
                    "抗体结果": "adt",
                    "安慰剂对照": "controlled",
                    "空间邻域": "niche",
                    "比较": "catalog",
                    "登记信息": "project",
                    "细胞程序": "program",
                    "来源分组": "block",
                }[m[2]],
                project=m[1],
            )
        ]
    if q in ("牙周炎有哪些一致的甲基化位点", "牙周炎的甲基化位点"):
        return "按同向联合检验排序。仅 bh < 0.05 的位点通过筛选。两项检测尺度不同。", [
            dict(tool="gingiva")
        ]
    if q == "哪些炎症程序跨系统重复":
        return "按联合检验排序，仅 p_bh < 0.05 的组合通过筛选。应同时查看异质性。", [
            dict(tool="recurrence")
        ]
    if m := match("(.+?)的(数据覆盖|单细胞比例|细胞程序|组织评分|安慰剂对照)"):
        return "只统计本次归档。一个项目可以产生多个比较。", [
            dict(
                tool={
                    "数据覆盖": "coverage",
                    "单细胞比例": "composition",
                    "细胞程序": "program",
                    "组织评分": "bulk",
                    "安慰剂对照": "controlled",
                }[m[2]],
                disease=dx(m[1]),
            )
        ]
    raise ValueError()


def ask(text, limit=10):
    try:
        note, jobs = plan(text)
        data = [query(**k, limit=limit) for k in jobs]
    except ValueError:
        return dict(
            status="unsupported",
            answer="问题或筛选条件未识别。可按基因、疾病或项目编号查询公开研究数据，不提供诊疗建议。",
            evidence=[],
        )
    n = sum(a["total"] for a in data)
    if not n:
        return dict(
            status="no_match", answer="没有匹配的记录。不能据此判断没有关联。", evidence=data
        )
    z = data[0]
    r = z["rows"]
    k = z["request"]["tool"]
    main = ""
    if k == "ibd":
        main = " ".join(
            ("对健康参照" if a["reference"] == "control" else "对同病未炎症参照")
            + f"的两组效应为 {a['discovery']:+.3f} 和 {a['replication']:+.3f}，联合 q = {a['bh']:.3g}。"
            for a in r
        )
    if k == "controlled":
        main = " ".join(
            f"{a['project']} 的评分变化差为 {a['difference']:+.2f} 点，95% CI {a['lo']:+.2f} 至 {a['hi']:+.2f}。"
            for a in r
        )
    if k == "coverage" and r:
        main = f"登记 {r[0]['registered']} 个项目，其中 {r[0]['projects']} 个进入比较模型。"
    if k == "shared" and data[1]["rows"]:
        a = data[1]["rows"][0]
        main = f"新增 bulk 方向检验覆盖 {a['systems']} 个系统，q = {a['bh']:.3g}。{a['diseases']} 个病种代表比较里，{a['aligned']} 个与预设方向一致。"
    if k in ("recurrence", "gingiva"):
        vals = query(**z["request"] | {"limit": 500})["rows"]
        field = "bh" if k == "gingiva" else "p_bh"
        if len(vals) == z["total"] or vals[-1][field] > 0.05:
            main = f"{sum(t[field] < 0.05 for t in vals)} / {z['total']} 项通过校正。"
    return dict(
        status="ok",
        answer=main + note,
        matched={u["request"]["tool"]: u["total"] for u in data},
        evidence=data,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("question", nargs="?")
    p.add_argument("--limit", type=int, default=10)
    p.add_argument("--jsonl", action="store_true")
    args = p.parse_args()

    def out(q):
        print(json.dumps(ask(q, args.limit), ensure_ascii=False, allow_nan=False), flush=True)

    if args.jsonl:
        for raw in sys.stdin:
            try:
                o = json.loads(raw)
            except ValueError:
                o = None
            out(o.get("question") if isinstance(o, dict) else None)
    else:
        out(args.question)
