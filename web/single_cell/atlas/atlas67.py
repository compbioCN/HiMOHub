"""Grouped public atlas. The existing ungrouped endpoints remain source records."""

import json
from collections import defaultdict, Counter
from functools import lru_cache
from pathlib import Path

import groups67 as g


def grouped(rows):
    classes = {v: k for k, v in g.INDEX["classes"].items()}
    sources = defaultdict(list)
    for r in rows:
        sources[r["name"]].append(r)
    totals, projects = Counter(), Counter()
    for i in range(len(g.INDEX["projects"])):
        for r in g.rows(i, "subtype"):
            projects[r["label"]] += 1
            totals[r["label"]] += r["n"]
    out, raw, lookup = [], [], {}
    for label, parts in sources.items():
        r = parts[0]
        assert len({(p["lineage"], p["color"]) for p in parts}) == 1
        ids = "|".join(p["cluster"] for p in parts)
        for p in parts:
            lookup[p["cluster"]] = ids
        m = dict.fromkeys(t.strip() for p in parts for t in p["markers"].split("|") if t.strip())
        counts = {k: sum(int(p[k]) for p in parts) for k in ("n", "cell", "nucleus")}
        assert counts["n"] == totals[label] == counts["cell"] + counts["nucleus"]
        color = g.COLORS[label]
        out.append(
            dict(
                name=label,
                cluster=ids,
                lineage=r["lineage"],
                type=classes[r["color"]],
                **counts,
                projects=projects[label],
                markers="|".join(m),
                color=r["color"],
                subcolor=color,
                id=len(out),
            )
        )
        # Preserve the reference atlas histogram index. atlas52 computes one density maximum
        # and one bounding box over the combined set of occupied bins for this key.
        raw.append([dict(p, cluster=ids, subcolor=color) for p in parts])
    assert (
        len(rows) == len(lookup) == 258
        and len(out) == len(totals) == 176
        and sum(totals.values()) == 23031807
    )
    return out, raw, lookup


def install(v27, assets):
    assets.setdefault("atlas-overview.js", Path(__file__).with_name("atlas-overview.js"))
    scope = v27.serve.__globals__
    if scope.get("_atlas67"):
        return
    original = scope["handle"]
    rows, raw, lookup = grouped(v27.records("atlas"))

    # The legacy service loads its chart into server.assets on startup.
    import wheel67

    assets67 = wheel67.assets(rows)
    get = v27.Handler.do_GET

    def serve_chart(self):
        if self.path.split("?", 1)[0] in assets67:
            self.server.assets.update(assets67)
        return get(self)

    v27.Handler.do_GET = serve_chart

    @lru_cache(maxsize=24)
    def view(ids, mode, local, by_cluster):
        return v27.atlas52.response(
            [r for i in ids for r in raw[i]], v27.matrices(local), mode, by_cluster
        )

    def handle(path, args):
        if args.get("grouped") != "1" or not (
            path == "/api/atlas-view"
            or (args.get("id") == "atlas" and path in ("/api/table", "/api/download"))
        ):
            return original(path, args)
        args = dict(args)
        if args.get("clusters"):
            # Resolve historical deep links to all source IDs for the same annotation.
            args["clusters"] = ",".join(lookup.get(k, k) for k in args["clusters"].split(","))
        ids, mode, local, by_cluster = v27.atlas52.selection(args, rows)
        if path == "/api/atlas-view":
            data = view(ids, mode, local, by_cluster)
        else:
            result = [rows[i] for i in ids]
            if mode:
                opposite = "cell" if mode == "nucleus" else "nucleus"
                result = [dict(r, n=r[mode], **{opposite: 0}) for r in result]
            if path == "/api/download":
                fields = {
                    "type": "cell_type",
                    "name": "subtype",
                    "n": "profiles",
                    "cell": "single_cells",
                    "nucleus": "single_nuclei",
                    "projects": "projects_all_modalities",
                    "cluster": "source_clusters",
                    "markers": "source_markers",
                    "color": "cell_type_color",
                    "subcolor": "subtype_color",
                }
                export = [{v: r[k] for k, v in fields.items()} for r in result]
                return "text/tab-separated-values", v27.output_tsv(export), "atlas_subtypes.tsv"
            data = dict(release=v27.version, count=len(result), rows=result)
        return "application/json", json.dumps(data, ensure_ascii=False, allow_nan=False), ""

    scope.update(handle=handle, _atlas67=True)
    v27.handle = handle
