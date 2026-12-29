"""Read-only on-demand spatial contrasts. No result is written to another request."""

from statistics import median
from collections import defaultdict
import math
import re

import multi325
import paired335
import space336
from space336 import route

SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}")
ANCHORS = {
    (p, dx): space336.FACTS[p, dx, "S100A8"]["section"]
    for dx, projs in route.COVER.items()
    for p in projs
}


def require(test):
    if not test:
        raise ValueError("Spatial data and verified linkage must refer to the same panel")


class Catalog:
    def __init__(self, sp, diseases=None):
        self.sp = sp
        # Match disease names after removing real gene symbols. CD3D and
        # IL22RA1 must never be interpreted as disease abbreviations.
        other = {"哮喘", "克罗恩病", "类风湿关节炎", "asthma", "rheumatoid arthritis"}
        for code, entry in (diseases or {}).items():
            if code in ("PsA", "PsO", "AtD", "LP"):
                continue
            for field in ("label", "disease"):
                term = entry.get(field)
                if term and len(term) >= 2 and term not in route.DX:
                    other.add(term)
        self.other_disease = re.compile(
            "|".join(
                re.escape(t)
                if not t.isascii()
                else r"(?<![A-Za-z0-9])" + re.escape(t) + r"(?![A-Za-z0-9])"
                for t in sorted(other)
            ),
            re.I,
        ).search
        self.panel = {}
        for p in route.PROJECTS:
            sid = ANCHORS[p, "Psoriasis"]
            names, index = sp.features(sid)
            require(len(names) == len(index) and len(names) == sp.META[sid]["genes"])
            self.panel[p] = {str(name).upper(): str(name) for name in names}
            require(self.panel[p].keys() == index.keys())
        candidates = set.union(*(set(d) for d in self.panel.values()))
        self.symbols = frozenset(name for name in candidates if SYMBOL.fullmatch(name))
        self.invalid = frozenset(candidates - self.symbols)
        require(set(route.GENES[:-1]) <= self.symbols and "MISSING322" not in self.symbols)

    def read(self, req):
        facts = {}
        dynamic = [g for g in req.genes if g not in route.GENES]
        for p in req.projects:
            for gene in req.genes:
                if gene not in dynamic:
                    key = (p, req.disease, gene)
                    facts[key] = space336.FACTS[key].copy()
            if dynamic:
                require(1 <= len(dynamic) <= 2 and all(g in self.symbols for g in dynamic))
                k = ANCHORS[p, req.disease]
                with multi325.gate:
                    data = multi325.related(
                        self.sp, dict(view="multi325", id=k, genes=",".join(dynamic))
                    )
                facts.update(self._collect(req, p, dynamic, data))
        return facts

    def _collect(self, req, p, genes, data):
        dx = req.disease
        key = ANCHORS[p, dx]
        require(
            data["id"] == key
            and data["project"] == "GEO/" + p
            and data["unit"] == "spots"
            and data["platform"] == "Visium"
            and data["tissue"] == "Skin"
            and data["panel_size"] == len(self.panel[p])
            and data["excluded"] == 0
        )
        # A missing verified join is a data error. Never substitute means from unrelated sections.
        link = data.get("linked335") or paired335.linked(data)
        require(link is not None)
        (group,) = [x for x in link["groups"] if x["disease"] == dx]
        require(len(group["markers"]) == len(genes))
        ids = set()
        sides = defaultdict(list)
        for entry in data["sections"]:
            sid = entry["id"]
            require(
                sid not in ids and entry["project"] == data["project"] and sid in link["records"]
            )
            require([r["gene"].upper() for r in entry["rows"]] == genes)
            ids.add(sid)
            for state in route.STATES:
                if entry["condition"] == dx + " · " + state:
                    sides[state].append(entry)
        require(ids == link["records"].keys())
        out = {}
        for j, gene in enumerate(genes):
            present = gene in self.panel[p]
            name = self.panel[p].get(gene, gene)
            stat = dict(
                project=p,
                disease=dx,
                section=key,
                gene=name,
                measured=present,
                n_pairs=group["n_pairs"],
                n_donors=group["n_donors"],
            )
            paired = group["markers"][j]
            require(paired["gene"] == name and len(paired["details"]) == stat["n_pairs"])
            for state in route.STATES:
                entries = sides[state]
                count = len(entries)
                require(count and count == group["n_" + state + "_records"])
                stat["n_" + state + "_records"] = count
                stat["n_" + state + "_donors"] = len(
                    {link["records"][s["id"]]["donor"] for s in entries}
                )
                detect, moran = [], []
                for section in entries:
                    m = section["rows"][j]
                    require(m["gene"] == name and section["n"] > 0)
                    if not present:
                        require(
                            m["status"] == "Not in panel"
                            and m["positive"] is None
                            and m["I"] is None
                        )
                        continue
                    pos = m["positive"]
                    require(type(pos) is int and 0 <= pos <= section["n"])
                    detect.append(pos / section["n"] * 100)
                    if m["status"] == "Tested":
                        require(math.isfinite(m["I"]) and 1 <= m["position"] <= section["tested"])
                        moran.append(m["I"])
                    else:
                        require(m["status"] == "Not tested" and m["I"] is None)
                for metric, values in [("detection", detect), ("moran", moran)]:
                    stat["n_" + metric + "_" + state] = len(values)
                    stat["median_" + metric + "_" + state] = median(values) if values else None
            for metric, unit in [("detection", "pp"), ("moran", "I")]:
                n = paired["n_" + metric]
                diff = paired["median_delta_" + unit]
                require(
                    0 <= n <= stat["n_pairs"] and (diff is None if n == 0 else math.isfinite(diff))
                )
                stat["n_" + metric] = n
                stat["median_delta_" + unit] = diff
                for direction in ("up", "down", "tied"):
                    field = metric + "_" + direction
                    stat[field] = paired[field]
                require(sum(stat[metric + "_" + k] for k in ("up", "down", "tied")) == n)
            require(stat["n_detection"] == (stat["n_pairs"] if present else 0))
            out[p, dx, gene] = stat
        return out
