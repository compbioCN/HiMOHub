"""Add exact, evidence-backed spatial donor joins without generating new contrasts."""

from functools import lru_cache, wraps
from pathlib import Path
import json

D = Path(__file__).resolve().parent
DEFAULT = D.parents[1] / "HiMOHub_step345/public"
FIELDS = ("project", "tissue", "platform", "unit")


@lru_cache(1)
def load():
    content = json.loads((D / "mapping.json").read_text())
    if content.get("schema") != 1:
        raise ValueError("Unknown donor mapping schema")
    return content["studies"], content["sections"]


def linked(data):
    import across253

    studies, records = load()
    project = data.get("project")
    proof = studies.get(project)
    anchor = data.get("id")
    if not proof or anchor not in records or "linked335" in data:
        return None
    head = records[anchor]
    if any(head[k] != data.get(k) for k in FIELDS):
        return None
    matched = {i: v for i, v in records.items() if all(v[k] == head[k] for k in (*FIELDS, "panel"))}
    rows = data.get("sections", ())
    if len(rows) != len(matched) or set(r.get("id") for r in rows) != matched.keys():
        return None
    out = {}
    for r in rows:
        i = r["id"]
        src = matched[i]
        if across253.INDEX.get(i) != head["panel"] or any(
            r.get(k) != src[k] for k in ("project", "unit", "n", "condition")
        ):
            return None
        if not src["donor"] or not src["source"]:
            return None
        out[i] = {k: src.get(k) for k in ("donor", "sample", "source", "site")}
    return dict(
        records=out,
        unit=proof["unit"],
        sample_type=proof["sample_type"],
        donor_field=proof["donor_field"],
        groups=[],
        evidence347=dict(
            basis=proof["basis"],
            note=proof["note"],
            url=proof["url"],
            metadata=proof["metadata"],
            donors=len({x["donor"] for x in out.values()}),
        ),
    )


def install(multi325):
    if getattr(multi325.related, "_coverage347", False):
        return
    previous = multi325.related

    @wraps(previous)
    def related(sp, d):
        result = previous(sp, d)
        evidence = linked(result)
        if evidence:
            result["linked335"] = evidence
        return result

    related._coverage347 = True
    multi325.related = related


def server_patch(src, once):
    anchor = "paired335.install(multi325)"
    return once(src, anchor, anchor + "\nimport coverage347\ncoverage347.install(multi325)")


def patch(js, css):
    def swap(old, new):
        nonlocal js
        if js.count(old) != 1:
            raise ValueError("S345 anchor absent or ambiguous: " + old[:50])
        js = js.replace(old, new)

    anchor = "            if(pack.length===1){\n              host.textContent='No other section"
    swap(anchor, (D / "evidence.js").read_text() + anchor)
    swap(
        "              more.remove();return\n            }\n            // Eligibility",
        "              source347()\n              more.remove();return\n            }\n            // Eligibility",
    )
    swap(
        "            if(levels.length>1){",
        "            if(levels.length>1||evidence347?.donors<pack.length){",
    )
    swap(
        "section.innerHTML='<summary>Compare all '+levels.length+' conditions</summary>'",
        """section.innerHTML=levels.length===1?'<summary>Compare record and donor medians</summary>':'<summary>Compare all '+levels.length+' conditions</summary>'""",
    )
    swap("            display345(false)", "            display345(false)\n            source347()")
    swap(
        "...columns335,...(fold345?",
        "...columns335,...(evidence347?['source_site','donor_evidence','donor_field','metadata','source_url','scope_note']:[]),...(fold345?",
    )
    swap(
        "...columns335.map(k=>linked335.records[s.id][k]),...(fold345?",
        "...columns335.map(k=>linked335.records[s.id][k]),...(evidence347?[linked335.records[s.id].site,evidence347.basis,linked335.donor_field,evidence347.metadata,evidence347.url,evidence347.note]:[]),...(fold345?",
    )
    return js, css + "\n" + (D / "style.css").read_text()


def build(out, src=None):
    src = Path(src) if src else DEFAULT
    dest = Path(out)
    dest.mkdir(exist_ok=True, parents=True)
    js, css = patch(*[(src / ("spatial30." + x)).read_text() for x in ("js", "css")])
    (dest / "spatial30.js").write_text(js)
    (dest / "spatial30.css").write_text(css)
