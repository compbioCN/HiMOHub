"""Tissue-limited detection on the named reference atlas.

Use the released group index directly for single-tissue projects. In a
project with mixed tissues or explicit phenotypes, count one sparse gene
column against the selected layout. Only aggregate counts enter the cache.
"""

from collections import Counter, defaultdict, OrderedDict
from statistics import median
from threading import Lock
from urllib.parse import urlencode
import re
import numpy as np
from evidence68 import TISSUES
import service42

SITES = tuple(TISSUES)
_PATTERNS = {k: re.compile(t[1], re.I) for k, t in TISSUES.items()}
_PATTERNS["Blood"] = re.compile(r"\bblood\b|\bPBL\b", re.I)
_PATTERNS["Colon"] = re.compile(r"colon|UBERON_0000059|^Sigmoid$", re.I)
_PATTERNS["Gut"] = re.compile(TISSUES["Gut"][1] + r"|^Sigmoid$", re.I)
_SITES_68 = {"Ascending Colon", "Descending Colon", "Rectum", "Sigmoid", "Terminal Ileum"}
_INFLAMED = {"inflamed", "inflamed tissue"}
_NEG_INFLAMED = {
    "uninflamed",
    "non_inflamed",
    "non-inflamed",
    "non inflamed",
    "non-inflamed tissue",
    "adjacent non-inflamed tissue",
    "healthy",
    "remission",
    "uninvolved",
    "non_pathological",
    "control",
}
_LESIONAL = {
    "lesional",
    "lesional vitiligo",
    "skin from hs lesion",
    "dermal layer of hs lesional skin",
    "epidermal layer of hs lesional skin",
    "lesional skin of hs",
}
_NEG_LESIONAL = {
    "healthy",
    "healthy skin",
    "skin from healthy donor",
    "control",
    "non-lesional",
    "nonlesional",
    "non-lesional vitiligo",
}
_FILTERS = (
    (1, ("inflammation", "r_activity", "r_lesion"), _INFLAMED, _NEG_INFLAMED),
    (2, ("r_lesion", "r_layer", "r_site"), _LESIONAL, _NEG_LESIONAL),
)


def _rate(k, n):
    return round(100 * k / n, 6) if n else None


def _summary(rows):
    scored = [r for r in rows if r["measured"]]
    profiles = sum(r["profiles"] for r in rows)
    measured = sum(r["measured"] for r in scored)
    detected = sum(r["detected"] for r in scored)
    sources = defaultdict(list)
    for r in scored:
        sources[r["source"]].append(r["id"])
    rates = [100 * r["detected"] / r["measured"] for r in scored]
    large = [v for v, r in zip(rates, scored) if r["measured"] >= 20]
    top = max(scored, key=lambda r: r["measured"], default=None)
    return dict(
        projects=len(rows),
        with_population=sum(r["profiles"] > 0 for r in rows),
        measured_projects=len(scored),
        measured_sources=len(sources),
        repeated_projects_by_source=[v for v in sources.values() if len(v) > 1],
        profiles=profiles,
        measured=measured,
        detected=detected,
        pooled_pct=_rate(detected, measured),
        median_project_pct=round(median(rates), 6) if rates else None,
        iqr_pct=np.quantile(rates, [0.25, 0.75]).round(6).tolist() if rates else None,
        projects_ge20=len(large),
        median_pct_ge20=round(median(large), 6) if large else None,
        largest_project=[top["id"], top["measured"], _rate(top["measured"], measured)]
        if top
        else None,
    )


def _codes(codes, expected, n):
    if (
        codes.shape != (n,)
        or codes.dtype.kind not in "iu"
        or codes.max() >= len(expected)
        or codes.min() < 0
        or not np.array_equal(np.bincount(codes, minlength=len(expected)), expected)
    ):
        raise ValueError("The label counts do not match the selected expression profiles.")
    return codes


def _filters(info, registry):
    """Positive labels are exact and field-specific. A conflicting negative wins."""
    result = {}
    for bit, keys, positive, negative in _FILTERS:
        records = []
        if bit == 1:
            records.append(
                ("SingleCell.inflammation", [r["label"] for r in info["fields"]["inflammation"]])
            )
        for field in keys:
            if field in registry:
                records.append(("ClinicalGroups." + field, [""] + registry[field]["labels"]))
        rules = []
        for name, labels in records:
            tags = [x.strip().casefold() for x in labels]
            states = tuple(1 if x in positive else -1 if x in negative else 0 for x in tags)
            if any(states):
                rules.append((name, states))
        if any(1 in states for name, states in rules):
            result[bit] = rules
    return result


class Engine:
    def __init__(self, b):
        self.b = b
        self._cache = OrderedDict()
        self._bytes = 0
        self._lock = Lock()
        self._stripes = [Lock() for _ in range(8)]
        self._lineages = set(b.C["lineages"])
        self._types = b.C["subtypes"]
        self._studies = []
        self._index = defaultdict(list)
        self.corrections = []
        self.labels = {k: Counter() for k in SITES}
        if (
            len(b.S) != 260
            or sum(t["n"] for t in b.S) != 23_031_807
            or len({t["source"] for t in b.S}) != 240
            or len(self._lineages) != 33
        ):
            raise ValueError("A verified reference selection is required.")
        for i, study in enumerate(b.S):
            info = b.sc.info(i)
            fields = info["fields"]
            clinical = service42.registry[i]["fields"]
            names = [r["label"] for r in fields["subtype"]]
            sizes = [r["n"] for r in fields["subtype"]]
            parent = defaultdict(list)
            for j, label in enumerate(names):
                parent[self._types[label]].append(j)
            if (
                info["id"] != i
                or info["n"] != study["n"]
                or len(names) != len(set(names))
                or sum(sizes) != info["n"]
                or {k: sum(sizes[j] for j in js) for k, js in parent.items()}
                != {r["label"]: r["n"] for r in fields["lineage"]}
                or [b.labels[j] for j in b.ixs[i, "subtype"]]
                != [[i, "subtype", s, n] for s, n in zip(names, sizes)]
            ):
                raise ValueError("Merged subtypes are inconsistent with the lineage or gene index.")
            labels = [r["label"] for r in fields["tissue"]]
            counts = [r["n"] for r in fields["tissue"]]
            original = labels
            remap = None
            basis = "SingleCell.tissue"
            if info["project"] == "GEO/GSE282122":
                # Verified complete anatomical site refinement of a broad intestinal label.
                site = clinical["r_site"]
                if (
                    labels != ["intestine"]
                    or set(site["labels"]) != _SITES_68
                    or site["omitted"]
                    or site["source"] != "Study annotation · site"
                ):
                    raise ValueError("The verified intestinal site map has changed.")
                labels, counts = site["labels"], site["totals"]
                remap = np.arange(-1, len(labels), dtype=np.int32)
            elif info["project"] == "GEO/GSE169136":
                # Only a row-level sampling location can refine the broad colon
                # annotation. In particular GSE290220 records disease extension.
                site = clinical["r_site"]
                if (
                    labels != ["colon"]
                    or "rectum" not in site["labels"]
                    or site["source"] != "GEO sample metadata · sampling location"
                    or site["omitted"]
                ):
                    raise ValueError("The verified sampling location map has changed.")
                target = site["labels"].index("rectum")
                n_rectum = site["totals"][target]
                if n_rectum != 8064:
                    raise ValueError(
                        "Rectal sampling metadata no longer match the verified release."
                    )
                labels, counts = ["colon", "rectum"], [info["n"] - n_rectum, n_rectum]
                remap = np.zeros(len(site["labels"]) + 1, dtype=np.int32)
                remap[0], remap[target + 1] = -1, 1
            if remap is not None:
                basis = "ClinicalGroups.r_site"
                self.corrections.append(
                    dict(
                        id=i,
                        project=info["project"],
                        original=original[0],
                        field=basis,
                        source=site["source"],
                        labels=dict(zip(labels, counts)),
                    )
                )
            if sum(counts) != info["n"] or len(set(labels)) != len(labels):
                raise ValueError("Missing tissue assignment.")
            for region, pat in _PATTERNS.items():
                indexes = tuple(j for j, label in enumerate(labels) if pat.search(label))
                if indexes:
                    self._index[region].append((i, indexes))
                    self.labels[region].update({labels[j]: counts[j] for j in indexes})
            self._studies.append(
                dict(
                    id=i,
                    project=info["project"],
                    n=info["n"],
                    source=study["source"],
                    fields=fields,
                    names=names,
                    sizes=sizes,
                    parent=dict(parent),
                    labels=labels,
                    counts=counts,
                    basis=basis,
                    remap=remap,
                    rules=_filters(info, clinical),
                )
            )

    def _reference(self, study, g):
        """One row per distinct single-cell display name, including all its original clusters."""
        i = study["id"]
        totals = self.b.data[g, self.b.ixs[i, "subtype"], 1:]
        sizes = np.asarray(study["sizes"])
        if (
            not np.isfinite(totals).all()
            or np.any(totals < 0)
            or np.any(totals[:, 1] > totals[:, 0])
            or np.any(totals[:, 0] > sizes)
            or not np.array_equal(totals, totals.astype(np.int64))
        ):
            raise ValueError("Invalid measured or detected profile counts.")
        return np.column_stack((sizes, totals.astype(np.int64)))

    def _mixed(self, study, g, reference):
        i, n = study["id"], study["n"]
        fields = study["fields"]
        clinical = service42.registry[i]["fields"]
        with np.load(self.b.sc.path(i) / "layout.npz", allow_pickle=False) as layout:
            subtype = _codes(layout["subtype"], study["sizes"], n)
            if study["basis"] == "SingleCell.tissue":
                tissue = _codes(layout["tissue"], study["counts"], n)
            else:
                with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as f:
                    site = _codes(f["r_site"], [0] + clinical["r_site"]["totals"], n)
                    tissue = _codes(study["remap"][site], study["counts"], n)
            flags = np.zeros(n, np.uint8)
            if study["rules"]:
                with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as f:
                    for bit, rules in study["rules"].items():
                        hit, conflict = np.zeros(n, bool), np.zeros(n, bool)
                        for name, states in rules:
                            key = name.split(".")[1]
                            if name.startswith("SingleCell."):
                                indices = _codes(layout[key], [r["n"] for r in fields[key]], n)
                            else:
                                meta = clinical[key]
                                indices = _codes(
                                    f[key], [n - sum(meta["totals"])] + meta["totals"], n
                                )
                            outcome = np.asarray(states, dtype=np.int8)[indices]
                            hit |= outcome == 1
                            conflict |= outcome == -1
                        flags[hit & ~conflict] |= bit
            dim = (len(study["names"]), len(study["labels"]), 4)
            code = (subtype.astype(np.int32) * dim[1] + tissue) * 4 + flags
        del subtype, tissue, flags
        vector = self.b.sc.values(i, [g])[:, 0]
        if vector.shape != (n,) or np.isinf(vector).any() or (vector < 0).any():
            raise ValueError("Invalid expression column.")
        size = int(np.prod(dim))
        table = np.stack(
            [
                np.bincount(x, minlength=size)
                for x in (code, code[np.isfinite(vector)], code[vector > 0])
            ],
            axis=1,
        ).reshape((*dim, 3))
        if not np.array_equal(table.sum(axis=(1, 2)), reference) or not np.array_equal(
            table[:, :, :, 0].sum(axis=(0, 2)), study["counts"]
        ):
            raise ValueError("Tissue counts are inconsistent with the expression index.")
        table.setflags(write=False)
        return table

    def _table(self, study, g):
        # No raw per-profile arrays enter the cache. Enforce both an entry and byte limit.
        if len(study["labels"]) == 1 and not study["rules"]:
            return self._reference(study, g)[:, None, None, :]
        key = (study["id"], g)
        with self._stripes[hash(key) % len(self._stripes)]:
            with self._lock:
                if key in self._cache:
                    self._cache.move_to_end(key)
                    return self._cache[key]
            table = self._mixed(study, g, self._reference(study, g))
            with self._lock:
                self._cache[key] = table
                self._bytes += table.nbytes
                while len(self._cache) > 768 or self._bytes > 8 * 1024**2:
                    self._bytes -= self._cache.popitem(last=False)[1].nbytes
            return table

    def _query(self, gene, sites, population, level, inflamed, mucosa, lesional, breakdown):
        if (
            type(gene) is not str
            or len(gene) > 64
            or not gene.isascii()
            or gene.upper() not in self.b.sc._GENEMAP
            or not isinstance(sites, (list, tuple))
            or not 1 <= len(sites) <= 4
            or any(type(s) is not str or s not in SITES for s in sites)
            or len(set(sites)) != len(sites)
            or level not in ("lineage", "subtype")
            or type(population) is not str
            or population not in (self._lineages if level == "lineage" else self._types)
            or any(type(x) is not bool for x in (inflamed, mucosa, lesional))
        ):
            raise ValueError(
                "Choose one atlas gene, one named population and up to four distinct tissues."
            )
        g = self.b.sc._GENEMAP[gene.upper()]
        gene = self.b.sc._GENES[g]
        bits = int(inflamed) + 2 * int(lesional)
        regions = {}
        result = dict(
            gene=gene,
            sites=list(sites),
            population=population,
            level="subtype" if breakdown else level,
            inflamed=inflamed,
            mucosa=mucosa,
            lesional=lesional,
            regions=regions,
        )
        for site in sites:
            rows, mixed = [], []
            parts = defaultdict(list)
            tissue_labels, basis_labels = Counter(), Counter()
            for i, candidates in self._index[site]:
                study = self._studies[i]
                if any(bit not in study["rules"] for bit in (1, 2) if bits & bit):
                    continue
                selected = [
                    j for j in candidates if not mucosa or "mucosa" in study["labels"][j].casefold()
                ]
                if not selected:
                    continue
                names = study["names"]
                if level == "lineage":
                    group = study["parent"].get(population, [])
                else:
                    group = [names.index(population)] if population in names else []
                cube = self._table(study, g)[:, selected, :, :]
                states = [j for j in range(cube.shape[2]) if j & bits == bits]
                counts = cube[:, :, states, :].sum(axis=2)
                total = int(counts[:, :, 0].sum())
                if not total:
                    continue
                if sum(study["counts"][j] for j in selected) != study["n"]:
                    mixed.append(i)
                within = counts[group, :, :].sum(axis=0)
                n, measured, hits = (int(x) for x in within.sum(axis=0))
                base = dict(id=i, project=study["project"], source=study["source"])
                if breakdown:
                    for j in group:
                        size, active, positive = (int(v) for v in counts[j, :, :].sum(axis=0))
                        if size:
                            parts[names[j]].append(
                                dict(base, profiles=size, measured=active, detected=positive)
                            )
                labels = {
                    study["labels"][k]: int(within[j, 0])
                    for j, k in enumerate(selected)
                    if within[j, 0] > 0
                }
                sources = [
                    name
                    for bit, rules in study["rules"].items()
                    if bit & bits
                    for name, states_ in rules
                    if 1 in states_
                ]
                tissue_labels.update(labels)
                if n:
                    basis_labels[study["basis"]] += n
                params = dict(id=i, tab="map", group=level, gene=gene)
                if group:
                    params["focus"] = population
                rows.append(
                    dict(
                        base,
                        profiles=n,
                        measured=measured,
                        detected=hits,
                        pct=_rate(hits, measured),
                        all_profiles=study["n"],
                        tissue_profiles=total,
                        tissues=list(labels),
                        tissue_labels=labels,
                        tissue_source=study["basis"],
                        phenotype_sources=sources,
                        url="/study?" + urlencode(params),
                        url_scope="project",
                    )
                )
            summary = _summary(rows)
            region = dict(
                summary=summary,
                mixed_tissues=mixed,
                tissue_labels=dict(tissue_labels),
                tissue_sources=dict(basis_labels),
                tissue_profiles=sum(r["tissue_profiles"] for r in rows),
                refined_projects=[r["id"] for r in rows if r["tissue_source"] == "ClinicalGroups.r_site"],
            )
            if breakdown:
                region["subtypes"] = {name: _summary(part) for name, part in parts.items()}
                for key in ("profiles", "measured", "detected"):
                    if sum(r[key] for r in region["subtypes"].values()) != summary[key]:
                        raise ValueError(
                            "Named subtype counts do not add up to the selected population."
                        )
            else:
                region["rows"] = rows
            regions[site] = region
        return result

    def resolve(
        self, gene, sites, population, level="lineage", inflamed=False, mucosa=False, lesional=False
    ):
        return self._query(gene, sites, population, level, inflamed, mucosa, lesional, False)

    def subtypes(self, gene, sites, population, inflamed=False, mucosa=False, lesional=False):
        return self._query(gene, sites, population, "lineage", inflamed, mucosa, lesional, True)
