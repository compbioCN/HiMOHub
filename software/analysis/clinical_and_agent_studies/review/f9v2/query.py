import urllib.request as req, json, sys
from pathlib import Path
from urllib.parse import urlencode

L = Path(__file__).resolve().parent
op = req.build_opener(req.ProxyHandler({}))


def rq(p, body=None):
    r = req.Request(
        "http://127.0.0.1:8765" + p,
        data=None if body is None else json.dumps(body).encode(),
        headers={"Content-Type": "application/json"},
    )
    return json.loads(op.open(r, timeout=120).read())


if __name__ == "__main__":
    for name, q, mode in [
        ("genes", "Which genes represent the S100 response program?", "team"),
        (
            "exclude",
            "Does S100 response coordination persist after excluding GSE163314? Report both estimates.",
            "single",
        ),
        (
            "clinical",
            "In endoscopic remission, how well do tissue and blood S100A8/A9 identify microscopic activity?",
            "single",
        ),
        (
            "sources",
            "Which GEO accessions provide the MSCCR biopsy and blood transcriptomes?",
            "team",
        ),
    ]:
        res = rq("/api/agent29", {"question": q, "mode": mode})
        print(name, res["error"], res["plan"], [v["role"] for v in res["trace"]], flush=True)
        if res["plan"]:
            assert rq("/api/replay29", {"plan": res["plan"]})["results"] == res["results"]
        (L / (name + ".json")).write_text(json.dumps(dict(question=q, **res), indent=2))
    for k in ["sc_52", "sc_81", "sc_12"]:
        rows = rq(
            "/api/himo29/plot?"
            + urlencode(dict(key=k, q="S100A12 VCAN S100A8 S100A9 APOBEC3A KCNJ15"))
        )
        (L / (k + ".json")).write_text(json.dumps(rows, indent=2))
        print(k, rows["count"])
