"""Add technical grouping to exact S-BIAD3788 panels without changing donor evidence."""

from functools import lru_cache, wraps
from pathlib import Path
import json

D = Path(__file__).resolve().parent
DEFAULT = D.parents[1] / "evidence_widgets/public"
PROJECT = "BioImage Archive/S-BIAD3788"
CONDITION = "Skin · clinical group not linked"


@lru_cache(1)
def load():
    return json.loads((D / "regions.json").read_text())


def linked(data):
    import across253

    if data.get("project") != PROJECT or "linked335" in data:
        return None
    anchor = data.get("id")
    panel = across253.INDEX.get(anchor)
    pack = load().get(panel)
    if not pack or anchor not in pack["records"]:
        return None
    records = pack["records"]
    if (data.get("tissue"), data.get("unit"), data.get("platform")) != ("Skin", "cells", "Xenium"):
        return None
    if data.get("panel_size") != pack["genes"] or data.get("excluded") != 130 - len(records):
        return None
    rows = data.get("sections") or ()
    if len(rows) != len(records) or {row.get("id") for row in rows} != records.keys():
        return None
    for row in rows:
        sid = row["id"]
        if across253.INDEX.get(sid) != panel or row.get("n") != records[sid]["retained_cells"]:
            return None
        if (row.get("project"), row.get("unit"), row.get("condition")) != (
            PROJECT,
            "cells",
            CONDITION,
        ):
            return None
    return dict(pack, panel=panel)


def install(multi325):
    if getattr(multi325.related, "_regions353", False):
        return
    previous = multi325.related

    @wraps(previous)
    def related(sp, d):
        data = previous(sp, d)
        evidence = linked(data)
        if evidence:
            return dict(data, regions353=evidence)
        return data

    related._regions353 = True
    multi325.related = related


def server_patch(src, once):
    anchor = "coverage347.install(multi325)"
    return once(src, anchor, anchor + "\nimport regions353\nregions353.install(multi325)")


def patch(js, css):
    def swap(old, new):
        nonlocal js
        if js.count(old) != 1:
            raise ValueError("Missing or ambiguous spatial anchor " + old[:60])
        js = js.replace(old, new)

    anchor = "            function render325(){"
    swap(anchor, (D / "technical.js").read_text() + anchor)
    swap(
        "const scope=pack.filter(s=>sel.value===",
        "const scope=tech353?filter353():pack.filter(s=>sel.value===",
    )
    swap("const status335=linked335?", """const status335=tech353?render353(scope):linked335?""")
    swap(
        "+scope.length+' sections</strong>",
        "+scope.length+(tech353?' regions':' sections')+'</strong>",
    )
    swap(
        "<th>Section</th><th>'+(fold345?",
        "<th>'+(tech353?'Region':'Section')+'</th><th>'+(tech353?'Technical codes':fold345?",
    )
    swap("esc(src345.get(s.id))", "(tech353?detail353(s):esc(src345.get(s.id)))")
    swap("...columns335,...(evidence347?", "...columns335,...fields353,...(evidence347?")
    swap(
        "...columns335.map(k=>linked335.records[s.id][k]),...(evidence347?",
        "...columns335.map(k=>linked335.records[s.id][k]),...values353(s),...(evidence347?",
    )
    swap(
        "suffix345+'_matched_sections.tsv'",
        "suffix345+(tech353?'_regions_'+(sel.value||'all')+'.tsv':'_matched_sections.tsv')",
    )
    swap(
        "wrap.innerHTML='<summary>Compare genes in this section</summary>",
        """const area353=m.project==='BioImage Archive/S-BIAD3788'?'Xenium region':'section'
   wrap.innerHTML='<summary>Compare genes in this '+area353+'</summary>""",
    )
    swap("info.textContent='Full section · '", "info.textContent='Full '+area353+' · '")
    swap(
        "info.textContent='Reading section results…'",
        "info.textContent='Reading '+area353+' results…'",
    )
    swap(
        "more.textContent='Compare matched sections'",
        """const areaName353=project==='BioImage Archive/S-BIAD3788'?'regions':'sections'
        more.textContent='Compare matched '+areaName353""",
    )
    swap(
        "host.setAttribute('aria-label','Matched sections')",
        "host.setAttribute('aria-label','Matched '+areaName353)",
    )
    swap(
        "host.hidden?'Compare matched sections':'Hide matched sections'",
        "(host.hidden?'Compare matched ':'Hide matched ')+areaName353",
    )
    swap("more.textContent='Hide matched sections'", "more.textContent='Hide matched '+areaName353")
    swap(
        "'<span role=\"status\">Matching sections…</span>'",
        """'<span role="status">Matching '+areaName353+'…</span>'""",
    )
    return js, css + "\n" + (D / "style.css").read_text()


def build(out, src=None):
    src = Path(src) if src else DEFAULT
    dest = Path(out)
    dest.mkdir(exist_ok=True, parents=True)
    js, css = patch(*[(src / ("spatial30." + x)).read_text() for x in ("js", "css")])
    (dest / "spatial30.js").write_text(js)
    (dest / "spatial30.css").write_text(css)
