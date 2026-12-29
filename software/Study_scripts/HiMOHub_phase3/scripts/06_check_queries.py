from pathlib import Path
from query import query, DB, ROOT
import sqlite3, sys, json, subprocess


def run():
    def ask(**kw):
        return query(tool="gene", **kw)

    assert ask(gene="ZZZNOHIT_12345")["status"] == "no_match"
    assert ask(gene="SLC2A3' OR '1'='1")["total"] == 0
    for bad in [
        dict(tool="other"),
        dict(tool="gene"),
        dict(limit=501),
        dict(offset=-2),
        dict(tool="gene", gene="x", sql="test"),
    ]:
        try:
            query(**bad)
        except ValueError:
            continue
        raise ValueError(bad)
    c = query(tool="catalog", limit=500)
    assert c["total"] == len(c["rows"]) == 238
    assert query(tool="bulk", limit=2)["total"] == 105
    assert query(tool="state", contrast="PD_gum")["total"] == 12
    assert query(tool="composition", contrast="PD_gum")["total"] == 14
    assert query(tool="bulk", project="GSE55235")["total"] == 2
    x = ask(gene="slc2a3", contrast="PD_gum", lineage="Neutrophil")["rows"]
    assert len(x) == 1
    x = x[0]
    assert x["n1"] == 9 and x["n0"] == 11 and x["proportion_n1"] == 10 and x["proportion_n0"] == 15
    assert (
        abs(x["effect"] - 1.58041471235564) < 1e-8
        and abs(x["proportion_pp"] - 1.41939864750632) < 1e-8
    )
    a = ask(gene="SLC2A3", disease="牙周炎", limit=500)
    assert a["rows"] == ask(gene="SLC2A3", disease="08.01", limit=500)["rows"]
    b = ask(gene="SLC2A3", disease="牙周炎", limit=10)
    assert (
        a["rows"]
        == b["rows"]
        + ask(gene="SLC2A3", disease="牙周炎", limit=500, offset=b["next_offset"])["rows"]
    )
    assert (
        ask(gene="SLC2A3", modality="snRNA", tissue="dorsolateral prefrontal cortex")["total"] > 0
    )
    assert ask(gene="TMEM45A", modality="spatial_RNA", disease="06.01")["total"] == 1
    assert query(tool="catalog", modality="Olink")["total"] == 1
    assert query(tool="catalog", modality="CpG_RNA", disease="08.02")["total"] == 1
    assert query(tool="catalog", modality="DNA_methylation", disease="牙周炎")["total"] == 1
    test = '{"tool":"catalog","limit":1}\n{"tool":"gene"}\n{"tool":"gene","gene":"fake_gene_xyz"}\n'
    ans = subprocess.check_output(
        [sys.executable, "-B", str(ROOT / "scripts/query.py"), "--jsonl"], input=test.encode()
    )
    assert [json.loads(i)["status"] for i in ans.splitlines()] == [
        "ok",
        "invalid_request",
        "no_match",
    ]
    with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as conn:
        assert any(
            "gene_idx" in r[-1]
            for r in conn.execute(
                "explain query plan select * from evidence where gene='SLC2A3' collate nocase"
            )
        )
        assert conn.execute("select count(*) from comparison where n1<1 or n0<0").fetchone()[0] == 0
        assert conn.execute("select count(distinct project) from bulk_scores").fetchone()[0] == 65
        assert (
            conn.execute(
                'select count(*) from measurement where typeof(p)!="real" or typeof(fdr)!="real" or typeof(effect)!="real"'
            ).fetchone()[0]
            == 0
        )
    return dict(
        status="PASS",
        tools=5,
        comparison_keys=c["total"],
        negative_controls="no_match and invalid requests",
        PD_SLC2A3_modalities=sorted(set(x["modality"] for x in a["rows"])),
        query_mode="read_only",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not bypass assertions")
    print(json.dumps(run(), indent=2))
