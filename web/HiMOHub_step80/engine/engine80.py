"""Read-only views of the published, independent bulk source estimates.

A source q belongs to one original comparison. A context q belongs to its
released all-reference test. Filtering and matching are descriptive here.
"""

from collections import Counter
from math import isfinite
import re
from urllib.parse import urlencode

_HEALTHY = re.compile(r"\bhealthy\b", re.I)
_CONTEXT = ("dx", "site", "family", "blocks", "case", "ref", "p", "q", "direction")
_SOURCE = (
    "project",
    "block",
    "features",
    "size",
    "case",
    "ref",
    "effect",
    "lo",
    "hi",
    "p",
    "q",
    "id",
    "contrast",
    "assay",
    "group1",
    "group0",
    "covariates",
    "unit",
    "role",
    "comparison",
)
# Require the same study contrast, reference labels and analysis units.
_MATCH = ("block", "project", "contrast", "group1", "group0", "unit", "case", "ref")


def _status(covered, n):
    if not covered:
        return "no_context"
    if not n:
        return "no_healthy"
    return "single" if n == 1 else "ok"


def _validated(row, sources):
    """Each released setting has already selected one comparison per source."""
    unique = {}
    for s in sources:
        block = s["block"]
        if (
            not block
            or not s["project"]
            or not s["contrast"]
            or not all(isfinite(s[k]) for k in ("effect", "lo", "hi"))
            or not all(0 <= s[k] <= 1 for k in ("p", "q"))
        ):
            raise ValueError("Invalid source test.")
        # Repeated identical input rows have no influence on the result.
        # Never select among conflicting rows by effect or q.
        if block in unique and unique[block] != s:
            raise ValueError("Inconsistent comparisons for one source.")
        unique[block] = s
    if (
        not unique
        or len(unique) != row["blocks"]
        or any(sum(s[k] for s in unique.values()) != row[k] for k in ("case", "ref"))
        or not all(0 <= row[k] <= 1 for k in ("p", "q"))
    ):
        raise ValueError("Source counts and released context do not match.")
    return tuple(unique[k] for k in sorted(unique))


class Engine:
    """Use the existing release in memory. Resolve only catalogue program IDs or names."""

    def __init__(self, release69):
        catalogue = release69.programs
        self.names = {pid: p["name"] for pid, p in catalogue["programs"].items()}
        self.names.update(release69.catalog_only)
        self._ids = {name.casefold(): k for k, name in self.names.items()}
        if len(self._ids) != len(self.names):
            raise ValueError("Ambiguous program names.")
        self._sites = {}
        self._contexts = {}
        for row in catalogue["rows"]:
            dx, site, family = (row[k] for k in ("dx", "site", "family"))
            key = (dx, site, family)
            if key in self._contexts or family not in catalogue["programs"]:
                raise ValueError("Inconsistent program catalogue.")
            self._sites[site.casefold()] = site
            rows = _validated(row, release69.sources["|".join(key)])
            self._contexts[key] = (row, rows)
        if len(self._contexts) != len(release69.sources):
            raise ValueError("Unlinked source records.")

    def _key(self, dx, site, program, healthy):
        if (
            not isinstance(dx, str)
            or not re.fullmatch(r"[0-9]{2}\.[0-9]{2}", dx)
            or not isinstance(site, str)
            or not re.fullmatch(r"[a-zA-Z][a-zA-Z _-]{0,63}", site)
            or not isinstance(program, str)
            or len(program) > 150
            or type(healthy) is not bool
        ):
            raise ValueError("Choose one disease, site, program and reference filter.")
        program = program.strip()
        family = self._ids.get(program.casefold(), program.upper())
        if family not in self.names:
            raise ValueError("Unknown program.")
        site = re.sub(r"\s+", "_", site.strip())
        return dx, self._sites.get(site.casefold(), site), family

    def resolve(self, dx, site, program, healthy=False):
        """Unfiltered context statistics are absent whenever a subset is requested.

        url always points to the original list of all tested source rows.
        A missing context has no source URL.
        """
        key = self._key(dx, site, program, healthy)
        dx, site, family = key
        raw, rows = self._contexts.get(key, (None, ()))
        # Project only public scalar keys into independent response objects.
        selected = [
            {k: s[k] for k in _SOURCE} for s in rows if not healthy or _HEALTHY.search(s["group0"])
        ]
        context = {k: raw[k] for k in _CONTEXT} if raw and not healthy else None
        url = "/api/source69?" + urlencode(dict(dx=dx, site=site, program=family)) if raw else ""
        return dict(
            dx=dx,
            site=site,
            program=family,
            name=self.names[family],
            healthy=healthy,
            status=_status(raw is not None, len(selected)),
            blocks=len(selected),
            positive=sum(s["effect"] > 0 for s in selected),
            negative=sum(s["effect"] < 0 for s in selected),
            higher_bh=sum(s["effect"] > 0 and s["q"] < 0.05 for s in selected),
            lower_bh=sum(s["effect"] < 0 and s["q"] < 0.05 for s in selected),
            reference_labels=dict(Counter(s["group0"] for s in selected)),
            all_reference_labels=dict(Counter(s["group0"] for s in rows)),
            all_blocks=len(rows),
            context=context,
            sources=selected,
            url=url,
        )

    def paired(self, dx, site, program, programB, healthy=False):
        """Descriptive overlap, one vote per matched source. No paired or pooled test."""
        a = self.resolve(dx, site, program, healthy)
        b = self.resolve(dx, site, programB, healthy)
        if a["program"] == b["program"]:
            raise ValueError("Choose distinct programs.")

        def identity(row):
            return tuple(row[k] for k in _MATCH)

        right = {identity(s): s for s in b["sources"]}
        matches = [(s, right[identity(s)]) for s in a["sources"] if identity(s) in right]
        if not a["all_blocks"] or not b["all_blocks"]:
            status = "no_context"
        elif not a["blocks"] or not b["blocks"]:
            status = "no_healthy"
        elif not matches:
            status = "no_common"
        else:
            status = _status(True, len(matches))

        up = [(x, y) for x, y in matches if x["effect"] > 0 and y["effect"] > 0]
        down = [(x, y) for x, y in matches if x["effect"] < 0 and y["effect"] < 0]
        return dict(
            dx=dx,
            site=a["site"],
            program=a["program"],
            programB=b["program"],
            healthy=healthy,
            status=status,
            a=a,
            b=b,
            common_contrasts=len(matches),
            both_positive=len(up),
            both_negative=len(down),
            opposite=sum(
                x["effect"] < 0 < y["effect"] or y["effect"] < 0 < x["effect"] for x, y in matches
            ),
            both_higher_bh=sum(x["q"] < 0.05 and y["q"] < 0.05 for x, y in up),
            both_lower_bh=sum(x["q"] < 0.05 and y["q"] < 0.05 for x, y in down),
            projects=[x["project"] for x, y in matches],
            pairs=[dict(a=x, b=y) for x, y in matches],
        )
