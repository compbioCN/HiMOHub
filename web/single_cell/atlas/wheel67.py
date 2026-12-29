"""Recompose the live class chart from the same subtype memberships as the UMAP."""

import json
from collections import Counter
from pathlib import Path


def assets(rows):
    wheel = Path(__file__).resolve().parents[2] / "cellular_landscape/release/Atlas_clusters_19.html"
    markup, script = wheel.read_text().split("<script>", 1)
    code, tail = script.split("</script>", 1)
    head, release = code.split("const data=", 1)
    data, last = json.JSONDecoder().raw_decode(release)
    start = 0
    modes = Counter()
    for key, q in data.items():
        q["start"] = start
        members = {v["id"]: v for v in q["k"]}
        items = []
        for r in rows:
            if r["lineage"] != key:
                continue
            site = {}
            for tag in r["cluster"].split("|"):
                original = members.pop(tag)
                assert original["name"] == r["name"]
                for s, (c, n) in original["site"].items():
                    pair = site.setdefault(s, [0, 0])
                    pair[0] += c
                    pair[1] += n
            assert [sum(p[j] for p in site.values()) for j in range(2)] == [r["cell"], r["nucleus"]]
            mode = (
                "Cell"
                if 10 * r["cell"] > 9 * r["n"]
                else ("Nucleus" if 10 * r["nucleus"] > 9 * r["n"] else "Mixed")
            )
            modes[mode] += 1
            items.append(
                dict(
                    id=r["cluster"],
                    name=r["name"],
                    c=r["cell"],
                    n=r["nucleus"],
                    site=site,
                    mode=mode,
                    color=r["subcolor"],
                )
            )
        assert not members and items
        assert (sum(p["c"] for p in items), sum(p["n"] for p in items)) == (q["c"], q["n"])
        q["k"] = sorted(items, key=lambda v: v["n"] / (v["n"] + v["c"]))
        start += len(items)
    assert start == 176 and sum(q["start"] < 88 for q in data.values()) == 16
    code = (
        head
        + "const data="
        + json.dumps(data, ensure_ascii=False, separators=(",", ":"))
        + release[last:]
    )
    code = code.replace("360/258", "360/176").replace("q.start<129", "q.start<88")
    code = code.replace("draw();choose('MonoMac.13')", "draw();choose(first(data.MonoMac))")
    code = code.replace("r.name+' ('+id+')'", "r.name")
    code = code.replace(
        "'<button>'+esc(t.name)+'<br><b>'+t.id+'</b></button>'",
        """'<button title="'+esc(t.id.split('|').join(', '))+'"><span style="color:'+t.color+'">●</span> '+esc(t.name)+'</button>'""",
    )
    code = (
        code.replace("Named cluster", "Subtype")
        .replace(" clusters", " subtypes")
        .replace("a cluster ID", "a source cluster ID")
    )
    code = code.replace(
        "rows.length+' search results'",
        "rows.length+(rows.length===1?' search result':' search results')",
    )
    markup = markup.replace("script-src 'unsafe-inline'", "script-src 'self'")
    markup = markup.replace("258 named clusters", "176 subtypes").replace(
        "named clusters", "subtypes"
    )
    markup = (
        markup.replace("by cluster", "by subtype")
        .replace(" clusters", " subtypes")
        .replace("one cluster", "one subtype")
    )
    markup = (
        markup.replace("Cluster profiles", "Subtype profiles")
        .replace("Find a cluster", "Find a subtype")
        .replace("cluster ticks", "subtype ticks")
    )
    for category, old in [("Cell", 167), ("Nucleus", 76), ("Mixed", 15)]:
        markup = markup.replace(f"({old})</span>", f"({modes[category]})</span>")
    return {
        "/atlas-clusters": (
            (markup + '<script src="/wheel19.js"></script>' + tail).encode(),
            "text/html",
        ),
        "/wheel19.js": (code.encode(), "text/javascript"),
    }
