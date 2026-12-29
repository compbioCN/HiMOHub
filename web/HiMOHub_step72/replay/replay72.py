"""Replay validated, named contrasts from the published assay matrices only."""

from urllib.parse import urlencode
import re


def url(args):
    """Build a replay URL from the arguments of an existing named comparison.

    Only release identifiers and numeric row selections go into the query.
    The public matrix determines the analysis units, pairing and test.
    """
    import cached46

    svc = cached46.svc
    key, record = svc.source(args)
    field, a, b = (args.get(k) for k in ("field", "a", "b"))
    groups = record["fields"].get(field, {})
    if field == svc.MANUAL or a == b or a not in groups or b not in groups:
        raise ValueError("Choose two published groups.")
    selector = {"bk": "key", "mx": "matrix"}[record["kind"]]
    query = {
        "idx": record["idx"],
        "mode": "contrast",
        selector: key,
        "selected": key,
        "field": field,
        "a": a,
        "b": b,
    }
    level = args.get("level")
    if level:
        if level not in ("gene", "probe"):
            raise ValueError("Unknown matrix level.")
        query["level"] = level
    rows = args.get("rows")
    if rows:
        if (
            not isinstance(rows, str)
            or len(rows) > 4800
            or not re.fullmatch(r"[0-9]+(?:-[0-9]+)?(?:,[0-9]+(?:-[0-9]+)?)*", rows)
        ):
            raise ValueError("Invalid row selection.")
        svc.columns(rows, 2**31 - 1, 250)
        query["rows"] = rows
    dest = "/assay?" + urlencode(query)
    if len(dest) > 5000:
        raise ValueError("Comparison link too long.")
    return dest


def patch(js):
    """Bind named groups and optional row selection before the first comparison."""
    start = "   const preset=par.get('field'),g1=par.get('a'),g2=par.get('b')"
    end = "  }catch(err){err30(host,err)}"
    if js.count(start) != 1 or js.count(end) != 1:
        raise ValueError("Unexpected matrix replay entry point.")
    replay = r"""   const preset=par.get('field'),g1=par.get('a'),g2=par.get('b')
   const linked=par.has('selected')&&!chosen.size
   if(linked){
    const same=par.get('selected')===p.key
    const replayRows=par.get('rows')||''
    const target=par.get('level')
    const actual=level?.value||(data.array?(data.genes?'gene':'probe'):'')
    const unique=['idx','selected','field','a','b','rows','level','key','matrix'].every(k=>par.getAll(k).length<=1)
    const labels=categories.includes(preset)&&g1!==g2&&[g1,g2].every(x=>x!==null&&Object.hasOwn(data.fields[preset],x))
    const rowsOK=!replayRows||/^[0-9]+(?:-[0-9]+)?(?:,[0-9]+(?:-[0-9]+)?)*$/.test(replayRows)
    if(!same||!unique||!labels||target&&target!==actual||!rowsOK){
     change()
     status.textContent='The linked comparison is unavailable for this matrix. Select groups and compare.'
     return
    }
    field.value=preset; first=g1;second=g2
    if(replayRows){
     form.elements.rows.value=replayRows
     form.querySelector('.m44advanced').open=true
    }
    controls()
    if(!run.disabled)form.requestSubmit()
   }else{
    change()
    if(Object.keys(data.context||{}).length&&!current()&&!run.disabled&&!chosen.size)form.requestSubmit()
   }
"""
    return js[: js.index(start)] + replay + js[js.index(end) :]
