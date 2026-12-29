"""Keep spatial report links aligned with the actual scope selected by S336/S340."""

from pathlib import Path
from functools import wraps
import json

D = Path(__file__).resolve().parent


def link(record, scope):
    """Only add controlled fragments to existing measured comparison and donor links."""
    old = record.get("url", "")
    if not old.startswith("/spatial?id=") or "#" in old:
        return record
    paired = "&paired335=1" in old
    level = scope.get("level")
    moran = scope.get("metrics") == ["moran"]
    if level == "donors" and (paired or not scope.get("genes")):
        fragment = "donors-moran" if paired and moran else "donors"
    elif not paired:
        return record
    elif level == "sections":
        fragment = "sections-moran" if moran else "sections"
    elif moran:
        fragment = "moran"
    else:
        return record
    return dict(record, url=old + "#" + fragment)


def install(assistant65):
    import molecule292

    original = molecule292.answer
    if getattr(original, "_metric360", False):
        return
    if not getattr(assistant65, "_space340", False):
        raise ValueError("Install the spatial evidence service before metric360.")

    # Apply before streamed previews, numbered evidence and reports are derived.
    @wraps(original)
    def answer(a, q, h, s, mode, version, online, emit, txt, records, *args, **kw):
        if version in (336, 340) and mode == "paired spatial skin" and records:
            scope = (kw.get("extra") or {}).get("space" + str(version))
            if scope and not scope.get("needs"):
                records = [link(r, scope) for r in records]
        return original(a, q, h, s, mode, version, online, emit, txt, records, *args, **kw)

    answer._metric360 = True
    molecule292.answer = answer


def once(text, anchor, new):
    if text.count(anchor) != 1:
        raise ValueError("Review spatial source anchor " + anchor[:80])
    return text.replace(anchor, new)


def ledger():
    data = json.loads((D.parent / "units335/mapping.json").read_text())["sections"]
    # An inquiry about people alone must never load an unrelated marker.
    picks = {
        k: v["donor"]
        for k, v in data.items()
        if v["project"] in ("GEO/GSE206391", "GEO/GSE202011") and v["donor"]
    }
    if len(picks) != 78:
        raise ValueError("Review donor/source mapping.")
    return json.dumps(picks, separators=(",", ":"))


def patch(s):
    def put(a, b):
        nonlocal s
        s = once(s, a, b)

    a = " function state(){"
    put(a, (D / "history.js").read_text().replace("__DONORS360__", ledger()) + "\n" + a)
    a = "   history.replaceState(null,'','/spatial?'+url)"
    put(a, "   if(keep360())return\n" + a)
    a = "      $('field').onchange=()=>{$('types').selectedIndex=0;map({layer:$('field').value})}"
    put(a, "      if(roster360&&keep360())showRoster360()\n" + a)
    a = "   input.oninput=clear"
    put(a, "   input.oninput=()=>{drop360();clear()}")
    put(
        "onclick=()=>{input.value='';clear();input.focus()}",
        "onclick=()=>{drop360();input.value='';clear();input.focus()}",
    )
    a = "              let selected=0,metric='detection'"
    put(a, a + "\n" + (D / "comparison.js").read_text())
    put("b.onclick=()=>{active=i;draw()}", "b.onclick=()=>{active=i;draw();remember360()}")
    a = "                buttons.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===active)))"
    put(
        a,
        a
        + "\n                mark360()\n                if(level360!=='paired')return other360(g)",
    )
    a = "part.querySelectorAll('button').forEach((b,i)=>b.onclick=()=>{metric=i?'moran':'detection';plot();part.querySelectorAll('button')[i].focus({preventScroll:true})})"
    put(a, a.replace("plot();", "plot();remember360();"))
    a = "                area.open=true;draw()"
    put(a, "                area.open=true;load360()")
    a = "                results.querySelectorAll('[data-gene335]').forEach((b,i)=>b.onclick=()=>{"
    i = s.index(a)
    j = s.index("results.querySelector('.export335')", i)
    chunk = s[i:j]
    put(chunk, once(chunk, "                  plot()", "                  plot();remember360()"))
    return s


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    result = {}
    for k in ("spatial30.js", "spatial30.css"):
        src = (
            Path(assets[k])
            if assets and k in assets
            else D / "inputs" / k
        )
        text = src.read_text()
        data = patch(text) if k.endswith(".js") else text + "\n" + (D / "style.css").read_text()
        result[k] = out / k
        result[k].write_text(data)
    return result
