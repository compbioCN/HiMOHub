from pathlib import Path
import json

h = Path(__file__).resolve().parents[1]
d = h / "portal/public"
w = (d / "workspace.js").read_text()
a = (d / "app.js").read_text().split("const menu={")[0].replace("let main", "let main")
m = json.loads((h / "landscape/data.json").read_text())
assert (
    len(m["labels"]) == 85
    and len(m["classes"]) == 33
    and len(m["clusters"]) == 258
    and len(m["tissues"]) == 56
)
# The standalone copy contains no sample identifiers or dependencies on the server.
js = (
    a
    + "\nconst epoch=1;let mapCache14=Promise.resolve("
    + json.dumps(m, ensure_ascii=False).replace("</", "<\\/")
    + ");\n"
    + w[w.index("async function landscape14") : w.index("function showDocs14")].replace(
        '<div class="bar"><a class="btn" href="/maps/landscape.pdf" target="_blank">Full 85-program PDF ↗</a><a class="btn" href="/maps/landscape.xlsx">Data workbook ↓</a><a href="#states">Program gene lists</a><a href="#networks">Coordinated programs</a><a href="#findings">Cross-disease tests</a></div>',
        "",
    )
    + "\nlandscape14(new URLSearchParams(),1);"
)
html = (
    """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>HiMOHub | Program landscape</title><style>"""
    + (d / "style.css").read_text()
    + (d / "workspace.css").read_text()
    + """body{margin:0 auto;padding:2vw;max-width:1570px} h1{font:700 25px Arial} #matrix14{max-height:78vh}.mh14 span{font-size:12px}.hover14{max-width:380px}</style></head><body><h1>HiMOHub · Program landscape</h1><div id="view"></div><script>"""
    + js
    + """</script></body></html>"""
)
(h / "release/Program_landscape.html").write_text(html)
