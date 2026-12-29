"""Audit the frozen panel exports, query fidelity and module replication."""

import json, os, hashlib
import pandas as pd, numpy as np
from scipy.stats import t, false_discovery_control
from pathlib import Path
from hub import Hub

P = Path(__file__).resolve().parent
os.chdir(P)


def read(s):
    return pd.read_csv(s, sep="\t")


def sha(p):
    return hashlib.file_digest(open(p, "rb"), "sha256").hexdigest()


def audit_inputs():
    hub = Hub()
    assert hub.c.execute("pragma query_only").fetchone()[0] == 1
    assert hub.c.execute("pragma integrity_check").fetchone()[0] == "ok"
    assert hub.ver == sha("release/provenance.tsv")
    for d in hub.tables.values():
        assert sha(P.parents[1] / d["path"]) == d["sha256"], d["name"]
    assert hub.c.execute("select sum(n) from clusters").fetchone()[0] == 23031807
    examples = json.load(open("benchmark/demo.json"))
    assert all(hub.ask(q) == a for q, a in examples.items())
    for msg in [
        "source for xxx",
        "What is best for a patient with SLE?",
        "drug A12 works?",
        "source for 0102_Blood_12 or 0102_Blood_06",
    ]:
        assert hub.ask(msg)["status"] == "unsupported"
    hub.close()
    env = json.load(open("benchmark/environment.json"))
    assert sha("hub.py") == env["parser"] and env["plan"] == sha("benchmark/gold.jsonl")
    x = read("benchmark/observations.tsv")
    assert len(x) == 5 * 120 * 4 and x.groupby(["profile", "task"]).sha256.nunique().max() == 1
    assert len(x.query('correct==1 and profile=="full"')) == 5 * 116
    assert not x.query('profile=="full" and kind=="missing"').correct.eq(0).any()
    return hub.ver


def bulk():
    a = read("bulk/replication.tsv")
    e = read("bulk/effects.tsv")
    z = read("bulk/tests.tsv").sort_values("module")
    assert e.groupby("module").block.nunique().equals(e.groupby("module").size())
    assert e["split"].value_counts().to_dict() == dict(discovery=442, within=748, cross=386)
    a = a.merge(e[["idx", "module", "split"]], on=["idx", "module"], validate="one_to_one")
    assert len(a) == len(e) == 1576 and np.nanmax(a[["de", "dl", "dh", "dp"]].values) < 1e-12
    rows = []
    for m, y in a.groupby("module"):
        gate = np.sign(y[y["split"] == "discovery"].effect.iloc[0])
        test = y[y["split"] != "discovery"]
        one = np.sort(np.where(test.effect * gate > 0, test.p / 2, 1 - test.p / 2))
        rows.append(dict(module=m, p_two=min(1, one[1] * (len(one) - 1)) if len(one) > 1 else 1.0))
    v = pd.DataFrame(rows)
    v["q_two"] = false_discovery_control(v.p_two)
    ck = z[["module", "q_two"]].merge(v, on="module")
    assert (ck.q_two_x - ck.q_two_y).abs().max() < 1e-11
    ck.to_csv("bulk/replicated_q.tsv", sep="\t", index=False)
    assert (ck.q_two_y < 0.05).sum() == 38
    return {
        "refits": len(e),
        "abs_error": a[["de", "dl", "dh", "dp"]].max().to_dict(),
        "q_two_max_error": (ck.q_two_x - ck.q_two_y).abs().max(),
    }


def export():
    import pymupdf as pdf

    results = []
    tab = read("panels.tsv")
    assert len(tab) == 24
    for s in ["F8", "S11", "S12"]:
        base = P.parent / "output" / s
        seen = tab[tab.panel.str.startswith(s)]
        for path in [base / (s + ".pdf")] + [base / "panels" / (k + ".pdf") for k in seen.panel]:
            with pdf.open(path) as doc:
                pg = doc[0]
                labels = [
                    z
                    for b in pg.get_text("dict")["blocks"]
                    if "lines" in b
                    for l in b["lines"]
                    for z in l["spans"]
                ]
                names = {a["font"] for a in labels}
                assert len(doc) == 1 and names == {"ArialMT", "Arial-BoldMT"}
                assert all(
                    a["color"] == 0 and "�" not in a["text"] and a["size"] >= 8.99 for a in labels
                )
                assert {a["text"] for a in labels if a["size"] > 13.9} == (
                    {k[-1] for k in seen.panel} if path.stem == s else {path.stem[-1]}
                )
                px = pg.get_pixmap(matrix=pdf.Matrix(3, 3), colorspace=pdf.csGRAY)
                j, i = np.nonzero(
                    np.frombuffer(px.samples, dtype="uint8").reshape(px.height, px.width) < 240
                )
                edges = [
                    int(min(i)),
                    int(min(j)),
                    int(px.width - 1 - max(i)),
                    int(px.height - 1 - max(j)),
                ]
                assert min(edges) > 0, (path, edges)
                results.append(
                    dict(
                        file=path.name,
                        sha256=sha(path),
                        fonts=sorted(names),
                        size_pt=sorted(set(round(x["size"], 1) for x in labels)),
                        clear_px_216dpi=edges,
                    )
                )
    return results


if __name__ == "__main__":
    audit = dict(db=audit_inputs(), model=bulk(), files=export())
    Path("audit.json").write_text(json.dumps(audit, indent=2))
    print("Verified", len(audit["files"]), "PDFs", audit["model"])
