"""Precompile only catalogue terms. Never keep user phrases between requests."""

import re
from contextvars import ContextVar
import evidence65, evidence68, free86

_cache = ContextVar("scope_memo89", default=None)


def install(agent):
    if getattr(agent, "_fast89", False):
        return
    terms = (
        set(agent.dx)
        | {d["label"] for d in agent.dx.values()}
        | set(agent.programs)
        | set(agent.cat["lineages"])
        | set(agent.cat["subtypes"])
        | {"S100"}
    )
    for names in evidence65.SYN.values():
        terms.update(names)
    compiled = {
        t: re.compile(r"(?<![0-9a-z])" + re.escape(t) + r"(?![0-9a-z])", re.I) for t in terms
    }
    fallback = evidence65.match

    def match(text, name):
        pat = compiled.get(name)
        if pat is not None:
            return pat.search(text)
        return fallback(text, name)

    evidence65.match = evidence68.match = match
    parse0, run0 = free86.selection, agent.run

    def parse(a, q, previous=None):
        memo = _cache.get()
        if not previous or memo is None or not all(isinstance(v, str) for v in previous.values()):
            return parse0(a, q, previous)
        key = (q, tuple(sorted(previous.items())))
        if key not in memo:
            result = parse0(a, q, previous)
            if len(memo) < 256:
                memo[key] = result.copy() if result else None
            return result
        result = memo[key]
        return result.copy() if result else None

    def run(question, online=False, emit=None, history=(), chart=None):
        token = _cache.set({} if history and chart is None else None)
        try:
            return run0(question, online, emit, history, chart)
        finally:
            _cache.reset(token)

    free86.selection = parse
    agent.run = run
    agent._fast89 = True
    agent._catalogue_patterns89 = len(compiled)
