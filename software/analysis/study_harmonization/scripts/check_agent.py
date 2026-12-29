from query import *
from ask import ask
import os

os.chdir(ROOT)
counts = {}
for name in TOOLS:
    a = query(name, limit=1, **({"gene": "STAT1"} if name == "gene" else {}))
    assert a["status"] == "ok" and len(a["rows"]) == 1, name
    json.dumps(a, allow_nan=False)
    counts[name] = a["total"]
cases = [
    ("SORBS1 在克罗恩病的绒毛底部杯状细胞中能复现吗", "ibd", 2),
    ("STAT1 有哪些跨系统证据", "transfer_source", 32),
    ("AIM2在新队列中能复现吗", "transfer", 1),
    ("牙周炎有哪些一致的甲基化位点", "gingiva", 1222),
    ("哪些炎症程序跨系统重复", "recurrence", 83),
    ("GSE296117 的细胞比例", "composition", 7),
    ("GSE201827 的安慰剂对照", "controlled", 1),
    ("GSE234713 的空间邻域", "niche", 189),
    ("GSE173081的登记信息", "project", 1),
    ("SLC2A3 在牙周炎中的表达", "gene", 67),
    ("PLTP 的共定位", "coloc", None),
    ("SPCS3 的遗传证据", "gwas", None),
    ("STAT1 的跨病种证据", "context", 50),
    ("CD44 的蛋白关联", "protein_flow", None),
    ("SAMD9L 的优先级", "priority", 1),
    ("类风湿性关节炎的数据覆盖", "coverage", 1),
    ("银屑病的安慰剂对照", "controlled", 2),
    ("RA的单细胞比例", "composition", None),
    ("哮喘的数据覆盖", "coverage", 1),
    ("牙周炎的细胞程序", "program", None),
    ("E-MTAB-8322的比较", "catalog", None),
    ("GSE201827 的来源分组", "block", 1),
    ("GSE134347的比较", "catalog", None),
    ("GSE201827的比较", "catalog", None),
    ("ZZZNOTAGENE12345在牙周炎中的表达", "no_match", 0),
    ("GSE00000000的比较", "no_match", 0),
    ("给我开药", "unsupported", 0),
    ("STAT1在虚构疾病中的表达", "unsupported", 0),
    ("STAT1 和 AIM2 的优先级", "unsupported", 0),
    ("SELECT * FROM measurement", "unsupported", 0),
]
for text, k, n in cases:
    ans = ask(text)
    assert ans["status"] == (k if n == 0 else "ok"), (text, ans.get("matched"))
    if n != 0:
        assert ans["matched"][k] > 0 and (n is None or ans["matched"][k] == n), (
            text,
            ans.get("matched"),
        )
    assert all(v["request_sha256"] for v in ans["evidence"])
for x in [
    dict(tool="nonexistent"),
    dict(tool="gene"),
    dict(tool="ibd", disease="CD"),
    dict(tool="gene", gene="A", limit=501),
    dict(tool="gene", gene="A", offset=-1),
    dict(tool="catalog", lineage=" "),
    dict(tool="project", limit=True),
]:
    try:
        query(**x)
    except ValueError:
        continue
    raise AssertionError(x)
assert not query("gene", gene="A' OR 1=1 --")["total"]
r = query("gene", gene="STAT1", limit=20)
assert query("gene", gene="stat1", offset=10, limit=10)["rows"] == r["rows"][10:]
assert query("trait", project="GCST000879")["rows"][0]["usable"] == 0
assert (
    query("readout", disease="08.01", gene="slc2a3", lineage="Epithelial")["rows"][0]["pattern"]
    == "expression_detected"
)
result = dict(
    status="PASS",
    tool_counts=counts,
    n_tools=len(counts),
    n_cases=len(cases),
    invalid_filters=7,
    pagination=True,
    questions=cases,
)
Path("logs/agent.json").write_text(json.dumps(result, ensure_ascii=False, indent=2))
print("PASS", len(counts), len(cases))
