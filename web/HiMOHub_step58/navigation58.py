"""Single page frame for the current and archive views of the portal."""

from pathlib import Path

ROOT = Path(__file__).resolve().parent
PUBLIC = ROOT / "public"
COUNTS = ROOT / "annotation" / "by_study"
NAV = (
    ("/", "Home"),
    ("/diseases", "Disease"),
    ("/datasets", "Dataset"),
    ("/classic#atlas", "Cell Atlas"),
    ("/gene", "Gene"),
    ("/classic#landscape", "Programs"),
    ("/analysis", "Analysis"),
    ("/spatial", "Spatial"),
    ("/workspace", "Upload &amp; Analyze"),
    ("/statistics", "Statistics"),
    ("/downloads", "Download"),
    ("/documentation", "Documentation"),
)
LINKS = "".join(f'<a href="{path}">{title}</a>' for path, title in NAV)
LOGO = '<a class="wordmark" href="/" aria-label="HiMOHub home"><img alt="" src="/v30/brand.svg" width="42" height="42">HiMO<span>Hub</span></a>'
CHAT = (
    '<svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" aria-hidden="true">'
    '<path d="M6 17H4a2 2 0 0 1-2-2V5a2 2 0 0 1 2-2h16a2 2 0 0 1 2 2v10a2 2 0 0 1-2 2h-8l-6 4Z"/>'
    '<path d="M6 13V9m4 4V6m4 7v-3m4 3V8"/></svg>HiMOAgent'
)


def frame(path, body):
    """Replace the template header, leaving scripts, downloads and upload policies intact."""
    page = body.decode("utf-8")
    path = path.rstrip("/") or "/"
    classic = path == "/classic"
    wheel = path == "/atlas-clusters"
    first = page.index("<header")
    last = page.index("</header>", first) + len("</header>")
    if classic:
        last = page.index("<main>", last)
    if wheel:
        # The standalone wheel has its own CSP in addition to the response policy.
        page = (
            page[:first].replace(
                "style-src 'unsafe-inline'", "style-src 'self' 'unsafe-inline';img-src 'self'"
            )
            + page[first:]
        )
        first = page.index("<header")
        last = page.index("</header>", first) + len("</header>")
    agent = (
        f'<button type="button" id="open37" aria-controls="panel37" aria-expanded="false">{CHAT}</button>'
        if 'id="panel37"' in page
        else f'<a id="open37" href="/research">{CHAT}</a>'
    )
    header = (
        f'<header class="hd" id="hub58"><nav aria-label="Main">{LOGO}'
        '<button id="hamburger" type="button" aria-controls="links" aria-expanded="false">Menu</button>'
        f'<div id="links">{LINKS}</div>{agent}</nav></header>'
    )
    css = ["hub58", "significance63"]
    scripts = ["plot-frame61", "significance63", "saved63", "nav58"]
    if classic:
        css += ["classic58", "atlas-overview"]
        scripts.append("atlas-overview")
    if path == "/study":
        css.append("study-annotation")
        scripts.extend(["study-annotation", "map-layers58"])
    resources = "".join(f'<link rel="stylesheet" href="/v30/{name}.css">' for name in css)
    # Install shared controls before the studies or the archive router can render.
    header += "".join(f'<script src="/v30/{name}.js"></script>' for name in scripts)
    head = page[:first]
    if wheel:
        head += resources + "<body>"
    else:
        head = head.replace("</head>", resources + "</head>", 1)
    if classic:
        head = head.replace('class="landing"', 'class="classic58 landing"', 1)
    return (head + header + page[last:]).encode("utf-8")
