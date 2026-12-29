"""Keep bilingual donor and batch follow-ups on an explicitly named public analysis."""

from functools import wraps
import re

import colon310
import donors321
import paired316
import subset307
from . import coverage, intent

dr = donors321.route
br = paired316.route
rt = colon310.rt


def _restrict_local_router():
    """A donor-only filter is a cross-study operation unless a local scope was selected."""
    if getattr(rt.state, "_follow337", False):
        return
    # Match the Chinese equivalents of "across studies". Keep the source
    # router's existing molecule, tissue, gene and exclusion checks.
    original_source = subset307.src.SOURCES
    across = re.compile(r"(?:跨|不同|多个|各个|各项|各|多项|所有)(?:研究|队列|数据集|项目)")
    subset307.src.SOURCES = lambda text: original_source(text) or across.search(text)
    source_route = subset307.src.route

    @wraps(source_route)
    def route(a, q, h):
        if (
            h
            and isinstance(q, str)
            and len(q) <= 320
            and (
                across.search(q)
                or re.search(r"\bacross (?:studies|cohorts|datasets|projects)\b", q, re.I)
            )
        ):
            # A self-contained cross-study question must not inherit a single
            # accession. If it needs any prior entity, use normal resolution.
            fresh = source_route(a, q, ())
            if (
                fresh
                and fresh.get("diseases") == ["UC"]
                and fresh.get("sites") == ["Colon"]
                and fresh.get("genes")
                and not fresh.get("accessions")
            ):
                return fresh
        return source_route(a, q, h)

    subset307.src.route = route
    original = rt.state

    @wraps(original)
    def state(a, q, h, anchor=None):
        s = original(a, q, h, anchor)
        if (
            anchor
            or not h
            or not s
            or s.get("error") != "donors"
            or s.get("region")
            or s.get("status")
            or s.get("batches") != "original"
        ):
            return s
        # Consider the most recent explicit study or segment. A new disease /
        # gene / organ search ends any earlier single-study scope.
        for turn in [dict(question=q), *reversed(h[-24:])]:
            text = turn.get("question", "")
            op = rt.parse(text) or {}
            if (
                op.get("project")
                or op.get("region")
                or op.get("status")
                or op.get("batches") in ("all", "shared")
            ):
                return s
            if op.get("studies") or op.get("dx") and op.get("organ") and op.get("gene"):
                break
            if turn.get("reset"):
                break
        return None

    state._follow337 = True
    rt.state = state


def _context(history):
    # A new study, reset or unrelated intervening question ends the prior operation.
    for start in range(len(history) - 1, max(-1, len(history) - 25), -1):
        step = history[start]
        if not isinstance(step, dict):
            return
        text = step.get("question", "")
        if not isinstance(text, str) or not text or len(text) > 220:
            return
        accessions = {v.upper() for v in subset307.ACCESSION.findall(text)}
        if accessions:
            if accessions == {donors321.PROJECT}:
                op = dr.parse(text)
                if op and dr.begin(op):
                    return donors321.PROJECT, history[start:]
            if accessions == {colon310.PROJECT}:
                op = rt.parse(br.pair_query(text) or text)
                if op and rt.new_query(op) and not op.get("error") and op.get("region"):
                    return colon310.PROJECT, history[start:]
            return
        if step.get("reset"):
            return


def _response(a, q, h, active, online, emit):
    selected = None
    changed = False
    for idx, turn in enumerate([*active, dict(question=q)]):
        text = intent.clean(turn["question"])
        gene = intent.switch(text) if idx else None
        timeline = intent.design(text)
        previous = selected
        if gene:
            selected = selected._replace(gene=gene)
            changed = True
        else:
            op = dr.parse(turn["question"])
            if timeline:
                # A time-course question does not request a different site or arm order.
                changed = True
            elif not op or idx and (op.get("project") or dr.RESET.search(text)):
                return
            else:
                if not idx:
                    selected = dr.Selection(op["gene"])
                selected = dr.change(selected, op)
    if not changed or not selected:
        return
    zh = bool(re.search("[一-龥]", q))
    prefix = ""
    counts = None
    if gene and previous.gene != gene:
        site = selected.sites[0] if len(selected.sites) == 1 else "all"
        counts = coverage.compare(previous.gene, gene, selected.reverse, site)
        if counts:
            prefix = coverage.statement(counts, zh)
    if timeline:
        prefix = (
            "不能按治疗前后配对。"
            if zh
            else "No. These groups cannot be paired across treatment time points. "
        )

    def preview(event):
        if prefix and event.get("preview"):
            event = dict(event, preview=prefix + event["preview"])
        emit(event)

    d = donors321.reply(a, q, h, selected, online, preview if emit else None, None)
    if prefix:
        d["result"]["answer"] = prefix + d["result"]["answer"]
    if counts:
        d["follow337"] = dict(coverage=counts)
        for record in d["records"]:
            row = record["stats"]
            if row["site"] == counts["site"]:
                row.update(
                    previous_gene=counts["previous"],
                    previous_comparison=counts["previous_url"],
                    measured_both_genes=counts["both"],
                    measured_only_previous=counts["previous_only"],
                    measured_only_current=counts["current_only"],
                    measured_neither_gene=counts["neither"],
                )
    return d


def _batch(a, q, h, active, online, emit):
    normalized = []
    changed = False
    shared = False
    for idx, turn in enumerate([*active, dict(question=q)]):
        raw = turn["question"]
        text = intent.clean(raw)
        action = intent.batches(text) if idx else None
        if action == "reuse":
            if not shared:
                return
            action = "both"
        if action:
            raw = "Compare all and shared batches" if action == "both" else "Shared batches only"
            changed = True
        pair = br.pair_query(raw)
        op = rt.parse(pair or raw)
        if not op and not (shared and br.why(raw)):
            return
        if op:
            if op.get("error") or op.get("studies") or op.get("batches") == "original":
                return
            if pair or op.get("batches") == "shared":
                shared = True
            elif set(op) & {"gene", "region", "organ", "dx", "status", "batches"}:
                shared = False
        normalized.append(dict(question=raw))
    if not changed:
        return
    prior = normalized[:-1]
    current = normalized[-1]["question"]
    derived = br.resolve(a, current, prior, None)
    mode, s = derived if derived else ("single", rt.state(a, current, prior))
    if not s or s.get("error") or not s.get("region") or s.get("studies"):
        return
    if mode == "pair":
        return paired316.compare(a, q, h, s, online, emit, None)
    return paired316.offer(colon310.reply(a, q, h, s, online, emit, None))


def install(assistant65):
    if getattr(assistant65, "_follow337", False):
        return
    _restrict_local_router()
    old = assistant65.run

    @wraps(old)
    def run(question, online=False, emit=None, history=(), chart=None):
        if (
            chart is None
            and isinstance(question, str)
            and 0 < len(question) <= 192
            and isinstance(history, (list, tuple))
            and history
            and not subset307.RESET(question)
        ):
            ctx = _context(history)
            if ctx:
                project, active = ctx
                fn = _response if project == donors321.PROJECT else _batch
                d = fn(assistant65, question, history, active, online, emit)
                if d is not None:
                    return d
        return old(question, online, emit, history, chart)

    assistant65.run = run
    assistant65._follow337 = True
