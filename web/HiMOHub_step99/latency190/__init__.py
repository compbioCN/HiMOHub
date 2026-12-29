"""Bounded reuse of immutable public atlas summaries and request-local parsing.

Each installed agent owns a read-only atlas index. No user question, answer,
history, query plan or user data are stored in that index.
"""

from contextvars import ContextVar, copy_context
from copy import deepcopy
from functools import lru_cache
from types import SimpleNamespace
from threading import get_ident

_ACTIVE = {"clinical70", "matched79", "paired_sites"}
_FIELDS = ("id", "population", "measured", "mean", "pct")


def _public_rows(agent):
    import evidence68

    original = agent._gene_rows
    b = agent.b
    gene_ids = b.sc._GENEMAP
    symbols = b.sc._GENES
    sites = tuple(evidence68.TISSUES)
    levels = ("lineage", "subtype")

    @lru_cache(maxsize=512)
    def aggregate(project, site_idx, level_idx, gene_idx):
        # Use the original site-selection and expression implementation for
        # this public project. Only typed catalogue IDs enter the cache.
        p = SimpleNamespace(tissues=(sites[site_idx],))
        rows = original([{"sc": project}], levels[level_idx], p, symbols[gene_idx])
        return tuple(tuple(row[f] for f in _FIELDS) for row in rows)

    def rows(studies, level, p, g):
        if (
            len(p.tissues) != 1
            or level not in levels
            or p.tissues[0] not in sites
            or g not in gene_ids
        ):
            yield from original(studies, level, p, g)
            return
        whole = []
        for study in studies:
            i = study["sc"]
            if all(evidence68._matches_tissue(p, t) for t in b.S[i]["tissue"]):
                whole.append(study)
            else:
                for values in aggregate(
                    int(i), sites.index(p.tissues[0]), levels.index(level), gene_ids[g]
                ):
                    yield dict(zip(_FIELDS, values))
        # The original code also appends whole-study rows after all tissue subsets.
        if whole:
            yield from original(whole, level, p, g)

    agent._gene_rows = rows
    agent._atlas190 = aggregate


def install(agent):
    if getattr(agent, "_latency190", False):
        return
    import tasks159

    _public_rows(agent)
    prev, old_route, old_edit = agent.run, agent.route, tasks159.edit
    current = ContextVar("routing190", default=None)

    def active():
        caches = current.get()
        if caches is None or caches[2] != get_ident():
            return
        # The underlying clinical router can take different decisions for
        # the same text while resolving paired or clinical history.
        if any(v.name in _ACTIVE for v in copy_context()):
            return
        return caches

    def route(q):
        caches = active()
        if caches is None or not isinstance(q, str) or len(q) > 600:
            return old_route(q)
        plans = caches[0]
        if q in plans:
            return deepcopy(plans[q])
        result = old_route(q)
        if (
            len(plans) < 64
            and not getattr(result, "groups79", None)
            and not getattr(result, "pair79", None)
        ):
            plans[q] = deepcopy(result)
        return result

    def edit(a, engine, q):
        state = active() if a is agent else None
        if state is None or not isinstance(q, str) or len(q) > 110:
            return old_edit(a, engine, q)
        edits = state[1]
        key = (id(engine), q)
        if key not in edits:
            value = old_edit(a, engine, q)
            # Keep the actual engine until request completion so a temporary
            # lookup cannot be collected and its object id reused in this turn.
            if len(edits) < 128:
                edits[key] = (engine, value)
            else:
                return value
        saved = edits[key][1]
        return dict(saved) if saved is not None else None

    def run(question, online=False, emit=None, history=(), chart=None):
        # No chart content or online provider data pass through these dictionaries.
        state = ({}, {}, get_ident()) if not online and chart is None else None
        token = current.set(state)
        try:
            return prev(question, online, emit, history, chart)
        finally:
            if state is not None:
                state[0].clear()
                state[1].clear()
            current.reset(token)

    agent.run = run
    agent.route = route
    tasks159.edit = edit
    agent._latency190 = True
