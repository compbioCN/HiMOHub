"""Stage only the supplied assets. Reuse the reviewed S336–348 evidence ranges."""

from pathlib import Path
import json, csv

D = Path(__file__).resolve().parent


def replace(text, anchor, new):
    if text.count(anchor) != 1:
        raise ValueError("Review changed source anchor " + anchor[:82])
    return text.replace(anchor, new)


def models():
    m = {"63|new63_synovium__Total": ["RA", "Total"], "82|x082_085_group0__Total": ["RA", "Total"]}
    with (D.parent / "coverage342/models.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["level"] == "all":
                continue
            p = "PI16" if r["level"] == "subtype" else r["clusters"]
            if p not in ("PI16", "T", "DC", "Fibroblast"):
                raise ValueError("Unexpected donor population")
            m[r["study_id"] + "|" + r["model"]] = [r["disease"], p]
    if len(m) != 10:
        raise ValueError("Donor model coverage changed")
    return m


def sites():
    # Use only symbols for which the S336 or S340 independent check found
    # measured detection in this exact disease and project.
    names = {
        "Psoriasis": "银屑病",
        "Atopic dermatitis": "特应性皮炎",
        "Psoriatic arthritis": "银屑病关节炎",
        "Lichen planus": "扁平苔藓",
    }
    rows = json.loads((D.parent / "space336/facts.json").read_text())["rows"]
    with (D.parent / "space340/truth.tsv").open() as f:
        rows.extend(csv.DictReader(f, delimiter="\t"))
    out = {}
    for r in rows:
        if not int(r["n_detection"]):
            continue
        k = r["project"] + "|" + r["disease"]
        a = out.setdefault(k, dict(zh=names[r["disease"]], genes=[]))
        if r["gene"] not in a["genes"]:
            a["genes"].append(r["gene"])
    if len(out) != 5:
        raise ValueError("Spatial coverage changed")
    return out


def scopes():
    js = (D / "scopes.js").read_text()
    for k, v in [("MODELS", models()), ("SITES", sites())]:
        js = replace(
            js, "__" + k + "356__", json.dumps(v, ensure_ascii=False, separators=(",", ":"))
        )
    return js


def agent(s):
    anchor = " const chat=Chat66.attach({form,mode,q,feed,scroll,legacy:hist,suggest:node('suggest'),run:node('run')});"
    return replace(
        s, anchor, anchor + "\n" + scopes() + "\n" + (D / "handoff.js").read_text() + ";\n"
    )


def study(s):
    anchor = "   change.hidden=!locked&&!hit"
    return replace(
        s,
        anchor,
        anchor
        + """
   window.Workflow356?.study(bar,panel,term,id,model,flip,selected)""",
    )


def spatial(s):
    anchor = """                part.querySelectorAll('button').forEach((b,i)=>b.onclick=()=>{metric=i?'moran':'detection';plot();part.querySelectorAll('button')[i].focus({preventScroll:true})})"""
    return replace(
        s,
        anchor,
        anchor
        + """
                window.Workflow356?.spatial(part,short(project),groups[active].disease,r.gene,metric,current)""",
    )


FILES = {"agent37.js": agent, "study44.js": study, "spatial30.js": spatial}


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    out = Path(out)
    incoming = {
        k: Path(assets[k])
        if assets and k in assets
        else D / "inputs" / k
        for k in FILES
    }
    results = {k: fn(incoming[k].read_text()) for k, fn in FILES.items()}
    out.mkdir(parents=True, exist_ok=True)
    for k, data in results.items():
        (out / k).write_text(data)
    return {k: out / k for k in results}


def install(assets, *, out):
    """Install into a temporary candidate asset map without touching source files."""
    compiled = build(out, assets=assets)
    assets.update(compiled)
    return compiled
