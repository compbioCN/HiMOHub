"""Stateless per-request chat context. Prior replies cannot contribute evidence IDs."""

import json

MAX_TURNS = 100
MAX_QUERY = 12000
MODEL_HISTORY = 96 * 1024
TEXT = {"question": MAX_QUERY, "answer": 4096, "hypothesis": 1024, "test": 1024, "validation": 1024}
LISTS = {"genes", "diseases", "programs", "accessions", "populations", "probes"}
FLAGS = {"zh", "overview", "design", "spatial", "marker", "methyl"}


def string(v, limit):
    if not isinstance(v, str) or len(v) > limit or "\x00" in v:
        raise ValueError("Invalid message")
    v.encode("utf-8")
    return v.strip()


def validate(history, blocked):
    if not isinstance(history, list) or len(history) > MAX_TURNS:
        raise ValueError("Invalid turns")
    checked = []
    for turn in history:
        if not isinstance(turn, dict) or set(turn) - TEXT.keys() - {"scope", "reset"}:
            raise ValueError("Invalid turn")
        t = {k: string(turn.get(k, ""), n) for k, n in TEXT.items()}
        if not t["question"] or any(blocked(s) for s in t.values() if s):
            raise ValueError("Invalid history")
        t["reset"] = turn.get("reset", False)
        s = turn.get("scope", {})
        if (
            not isinstance(t["reset"], bool)
            or not isinstance(s, dict)
            or set(s) - LISTS - FLAGS - {"keywords"}
        ):
            raise ValueError("Invalid scope")
        scope = t["scope"] = {}
        for k, v in s.items():
            if k in LISTS:
                if not isinstance(v, list) or len(v) > 3:
                    raise ValueError("Too many entities")
                scope[k] = [string(x, 160) for x in v]
            elif k in FLAGS:
                if not isinstance(v, bool):
                    raise ValueError("Invalid flag")
                scope[k] = v
        checked.append(t)
    return checked


def window(history, info):
    """Fit a timeline first, then expand the referenced and most recent turns."""
    if not history or info["reset"]:
        return []
    n = len(history)
    focus = info.get("from_turn") or n
    start = next((i for i in range(focus, 0, -1) if history[i - 1].get("reset")), 1)
    stop = next((i - 1 for i in range(focus + 1, n + 1) if history[i - 1].get("reset")), n)

    def entry(i, full):
        turn = history[i - 1]
        r = {"turn": i}
        for k in TEXT:
            if turn.get(k):
                value = turn[k]
                if full:
                    r[k] = value
                elif k in ("question", "answer", "hypothesis"):
                    # Bound the encoded JSON too, even for strings rich in escapes.
                    clip = value.encode("utf-8")[:200].decode("utf-8", "ignore")
                    while size(clip) > 240:
                        clip = clip[: len(clip) * 3 // 4]
                    r[k] = clip + ("…" if clip != value else "")
        return r

    def size(r):
        return len(json.dumps(r, ensure_ascii=False).encode("utf-8")) + 2

    chosen = {}
    budget = MODEL_HISTORY
    for i in range(start, stop + 1):
        r = entry(i, False)
        chosen[i] = r
        budget -= size(r)
    for i in dict.fromkeys([focus, *info.get("source_turns", []), *range(stop, start - 1, -1)]):
        if i not in chosen:
            continue
        r = entry(i, True)
        cost = size(r) - size(chosen[i])
        if cost <= budget:
            chosen[i] = r
            budget -= cost
    return list(chosen.values())
