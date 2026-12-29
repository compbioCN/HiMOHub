"""Canonical disease terms for local routing and empty source comparisons."""

import re
from sources89 import sources89 as sources

aliases = (
    (re.compile(r"(?<![a-z0-9])ANCA[\s‐‑–—-]+associated\s+vasculitis(?![a-z0-9])", re.I), "AAV"),
    (re.compile(r"(?<![a-z0-9])coeliac\s+disease(?![a-z0-9])", re.I), "Celiac disease"),
)


def normal(q):
    for rx, name in aliases:
        q = rx.sub(name, q)
    return q


def install(agent):
    if getattr(agent, "_names96", False):
        return
    old_route, old_run, groups = agent.route, agent.run, sources.group_records

    def route(q):
        return old_route(normal(q))

    def group_records(a, p, d):
        result = groups(a, p, d)
        if result is not None:
            return result
        # Continue the exact study question only after a donor answer with no
        # comparison. Never turn a rejected or partially populated set into zero.
        if not p["diseases"] or d.get("memory", {}).get("intent") != "donor":
            return
        if d["scope"]["diseases"] != p["diseases"] or d["scope"]["genes"] != p["genes"]:
            return
        if any(c["kind"] not in ("Catalogue", "Atlas") for c in d["records"]):
            return
        if not re.search(
            "没有.*匹配供者比较|No matching donor comparison", d["result"]["answer"], re.I
        ):
            return
        return {key: [] for key in p["diseases"]}

    def run(question, online=False, emit=None, history=(), chart=None):
        if not online and chart is None:
            question = normal(question)
            updates = None
            for i, r in enumerate(history):
                if not isinstance(r, dict) or not isinstance(r.get("question"), str):
                    continue
                original = r["question"]
                if "anca" not in original.lower() and "coeliac" not in original.lower():
                    continue
                text = normal(original)
                if text != original:
                    if updates is None:
                        updates = list(history)
                    updates[i] = dict(r, question=text)
            if updates:
                history = updates
        data = old_run(question, online, emit, history, chart)
        if not online and chart is None and "MASH" in data.get("scope", {}).get("diseases", []):
            if any(
                (r.get("model") or r.get("stats") or {}).get("case") == "MASLD / MASH"
                for r in data.get("records", ())
            ):
                text = (
                    "MASLD / MASH 为合并组，不能单独估计 MASH 的效应。"
                    if data["scope"].get("zh")
                    else "The pooled MASLD / MASH group does not provide a MASH-only estimate."
                )
                z = data["result"]
                data = dict(data, result=dict(z, answer=z["answer"] + " " + text))
        return data

    agent.route = route
    agent.run = run
    sources.group_records = group_records
    agent._names96 = True
