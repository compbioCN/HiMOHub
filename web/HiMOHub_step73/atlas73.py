"""Public UMAP membership, marker and donor-model lookups for the current project."""

from pathlib import Path
from urllib.parse import urlencode, parse_qs
from functools import lru_cache
from datetime import datetime, timezone
from collections import defaultdict
import json, re, math
from overlap import overlap73, rare73
import clinical70
from scoped71 import probability, CLINIC
from research66 import blocked

D = Path(__file__).resolve().parent
LEVELS = overlap73.LEVELS
TITLES = dict(local="Project types", lineage="Atlas types", subtype="Atlas subtypes")
ZH = dict(local="项目大类", lineage="图谱大类", subtype="图谱亚群")


def mapped_link(i, k, name=""):
    return "/study?" + urlencode(
        dict(id=i, tab="map", group=k, **(dict(focus=name) if name else {}))
    )


def num(x):
    if not isinstance(x, str) or not re.fullmatch(r"0|[1-9][0-9]{0,2}", x):
        raise ValueError("Check the selection.")
    return int(x)


def marker_p(row, k):
    v = row.get(k)
    return "<1e-300" if row.get("log10" + k, 0) > 300 else probability(v)


class Atlas:
    def __init__(self, sc, markers, agent, svc):
        self.sc, self.markers, self.agent, self.svc = sc, markers, agent, svc
        self.data = overlap73._data()
        self.counts = json.loads((D / "verify/counts.json").read_bytes())
        self.preview = json.loads((D / "preview.json").read_bytes())
        self.models = defaultdict(list)
        for r in agent.views71.models.values():
            self.models[int(r["id"])].append(r)
        for i, item in enumerate(self.data):
            f = sc.info(i)
            assert item["id"] == i and f["project"] == item["project"]
            assert item["n"] == self.counts[i]["all"]["n"] == self.preview[i]["n"] == f["n"]
            for k in LEVELS:
                assert item[k] == [[g["label"], g["n"]] for g in f["fields"][k]]
                assert [n for label, n in item[k]] == [r["n"] for r in self.counts[i][k]]
                assert sum(s for s, t in self.preview[i][k]) == self.preview[i]["shown"]
        assert sum(r["n"] for r in self.data) == 23031807

    def select(self, v):
        if set(v) != {"kind", "id", "level", "index"} or v["kind"] != "map":
            raise ValueError("Unknown selection.")
        i = num(v["id"])
        k = v["level"]
        if not isinstance(k, str) or k not in LEVELS or i >= len(self.data):
            raise ValueError("Select a project annotation.")
        j = num(v["index"]) if v["index"] != "" else None
        if j is not None and j >= len(self.data[i][k]):
            raise ValueError("Select a population.")
        return i, k, j

    def context(self, i, k, j):
        x = self.data[i]
        if j is not None:
            label, n = x[k][j]
            shown, nuclei = self.preview[i][k][j]
            meta = self.counts[i][k][j]
        else:
            label, n = "", x["n"]
            shown, nuclei = self.preview[i]["shown"], self.preview[i]["nuclei"]
            meta = self.counts[i]["all"]
        return dict(
            project=x["project"],
            study=i,
            level=k,
            group_index=j,
            group=label,
            project_profiles=x["n"],
            **meta,
            shown=shown or n,
            preview=shown,
            nuclei=nuclei,
            cells=n - nuclei,
            project_shown=self.preview[i]["shown"],
            pct=round(n * 100 / x["n"], 6),
            map=mapped_link(i, k, label),
        )

    def related(self, i, k, j):
        if j is None:
            raise ValueError("Select a population first.")
        x = overlap73.lookup(i, k, j)
        base = self.context(i, k, j)
        rows = []
        for key in LEVELS:
            if key == k:
                continue
            found = x[key].copy()
            # Include a same-name group even if it shares no members.
            for ix, (label, n) in enumerate(self.data[i][key]):
                if label == x["label"] and not any(v[0] == ix for v in found):
                    found.append([ix, label, n, 0])
            for ix, label, n, count in found:
                rows.append(
                    dict(
                        target_level=key,
                        target_index=ix,
                        target=label,
                        target_total=n,
                        shared=count,
                        selected_only=base["n"] - count,
                        target_only=n - count,
                        selected_pct=round(100 * count / base["n"], 6),
                        target_pct=round(100 * count / n, 6),
                        url=mapped_link(i, key, label),
                    )
                )
        return dict(selection=base, rows=rows)

    def endpoint(self, h, u):
        args = parse_qs(u.query, max_num_fields=3, keep_blank_values=True)
        if set(args) != {"id", "level", "index"} or any(len(a) != 1 for a in args.values()):
            raise ValueError("Check the selection.")
        v = dict(kind="map", **{k: t[0] for k, t in args.items()})
        return h.js(self.related(*self.select(v)))

    def map_payload(self, h, u):
        args = parse_qs(u.query, max_num_fields=3, keep_blank_values=True)
        if set(args) != {"id", "level"} or any(len(a) != 1 for a in args.values()):
            raise ValueError("Select an annotation.")
        i, k, _ = self.select(dict(kind="map", id=args["id"][0], level=args["level"][0], index=""))
        # Keep ordinary UMAP previews untouched. Add a separate group of real coordinates only for focus mode.
        with h.server.throttle:
            data = self.sc.query(dict(id=str(i), group=k, view="map"))
            add = {
                str(j): rare73.points(i, k, j)
                for j, (shown, _) in enumerate(self.preview[i][k])
                if not shown
            }
            return h.js(dict(data, focus73=add))

    @lru_cache(maxsize=160)
    def marker_rows(self, i, k, j, genes):
        args = dict(id=str(i), group=k, index=str(j), view="markers", sort="score", limit="3")
        if genes:
            args.update(direction="all", gene=",".join(genes))
        else:
            args.update(direction="up", q="0.05")
        z = self.markers.query(args)
        return [r for r in z["rows"] if not genes or r["gene"] in genes], bool(z.get("small_group"))

    def fits(self, i, k, j):
        if j is None:
            return [m for m in self.models.get(i, []) if m["level"] == "all"]
        if k == "local":
            return []
        group = self.sc.info(i)["fields"][k][j]
        # A merged subtype is identified by its name and the full, unordered set of numbered clusters.
        return [
            m
            for m in self.models.get(i, [])
            if (k == "lineage" and m["level"] == "class" and m["label"] == group["label"])
            or (
                k == "subtype"
                and m["level"] == "subtype"
                and m["label"] == group["label"]
                and set(m["cluster"].split("_")) == set(group["keys"])
            )
        ]

    @lru_cache(maxsize=96)
    def model_rows(self, dx, site, gene):
        return {r["key"]: r for r in clinical70.query(dx, site, gene)["rows"]}
