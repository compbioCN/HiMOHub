from query import query, ROOT, DB, TOOLS
from atlasio import *
import subprocess

d = json.loads(Path("logs/db.json").read_text())
for t in TOOLS:
    kw = {"tool": t}
    if t == "gene":
        kw["gene"] = "SLC2A3"
    a = query(**kw, limit=9)
    b = query(**kw, limit=4)
    c = query(**kw, offset=4, limit=5)
    assert a["rows"] == b["rows"] + c["rows"] and a["status"] == "ok", t
    if a["total"] > 4:
        assert b["next_offset"] == 4
assert query()["total"] == d["keys"]
assert query("bulk")["total"] == 169


def gene(g, **kw):
    return query("gene", gene=g, **kw)


a = gene("SLC2A3", contrast="PD_gum", lineage="Neutrophil")["rows"][0]
assert a["proportion_n1"] == 10 and a["n1"] == 9 and a["batch"] == "initial_atlas"
b = gene("SLC2A3", contrast="PD_periodontium_mixed")["rows"][0]
assert b["role"] == "mixed_only" and b["proportion_n1"] is None
assert abs(b["effect"] + 0.123) < 0.001
assert gene("SERPINB5", disease="08.01")["total"] > 0
assert gene("SERPINB5", disease="08.01")["rows"] == gene("SERPINB5", disease="牙周炎")["rows"]
assert gene("SERPINB5", modality="MS_LFQ")["total"] == 2
assert query("shared", lineage="MonoMac", gene="STAT1")["rows"][0]["holm"] < 0.05
assert query("drivers", gene="SORBS1", lineage="Epithelial")["total"] == 4
assert query("paired", gene="slc2a3")["rows"][0]["iut_bh"] < 0.05
assert query("saliva", gene="SERPINB5")["rows"][0]["holm20"] > 0.05
assert query("composition", contrast="AD_paired")["rows"][0]["role"] == "paired"
assert query("composition", contrast="PD_periodontium_mixed")["status"] == "no_match"
assert gene("Z_Z_Z__ZZZ")["status"] == "no_match"
assert gene("none' OR 1=1 --")["total"] == 0
for x in [{"tool": "gene"}, {"tool": "fake"}, {"offset": -1}, {"limit": 502}]:
    try:
        query(**x)
    except ValueError:
        continue
    raise ValueError(x)
line = subprocess.check_output(
    [sys.executable, "scripts/query.py", "--jsonl"],
    input=b'{"tool":"saliva","gene":"SERPINB5"}\ninvalid\n',
)
assert [json.loads(k)["status"] for k in line.splitlines()] == ["ok", "invalid_request"]
js(
    "logs/api_tests.json",
    dict(
        status="PASS",
        tools=list(TOOLS),
        contrast_keys=d["keys"],
        tests=[
            "pagination",
            "filters",
            "shared evidence",
            "same donor denominators",
            "incomplete annotation",
            "two batches",
            "negative controls",
            "JSONL",
        ],
    ),
)
