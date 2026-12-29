"""Follow an explicit history branch for public study overlap, using only user questions."""

import re
import ask147
from functools import wraps

PREFIX = re.compile(r"^\s*(?:回到第\s*(\d{1,3})\s*轮|Back to turn\s+(\d{1,3}))\s*[,，:：]\s*", re.I)


def branch(q, history):
    if not history or not isinstance(q, str) or len(q) > 280:
        return None
    # Avoid new parsing on the normal unbranched path.
    if not (
        PREFIX.match(q)
        or any(
            isinstance(r, dict) and PREFIX.match(str(r.get("question", ""))[:55])
            for r in history[-100:]
        )
    ):
        return None
    edits = []
    parent = None
    explicit = False
    i = len(history)
    floor = max(0, i - 100)
    while True:
        if not isinstance(q, str) or len(q) > 280:
            return None
        prefix = PREFIX.match(q)
        if prefix:
            target = int(prefix.group(1) or prefix.group(2)) - 1
            if target < floor or target >= i:
                return None
            if parent is None:
                parent = target + 1
                explicit = not edits
            q = q[prefix.end() :]
        else:
            target = i - 1
        edit = ask147._edit(q)
        if not edit:
            return None
        edits.append(edit)
        if "left" in edit[0]:
            if parent is None or prefix:
                return None
            state = None
            for change in reversed(edits):
                state = ask147._apply(state, change)
                if not state:
                    return None
            return state, parent, explicit
        if i < len(history) and history[i].get("reset"):
            return None
        if target < floor or not isinstance(history[target], dict):
            return None
        i = target
        q = history[i].get("question")


def install(agent):
    if getattr(agent, "_branch151", False):
        return
    previous = agent.run

    @wraps(previous)
    def run(question, online=False, emit=None, history=(), chart=None):
        choice = None if online or chart is not None else branch(question, history)
        if choice:
            state, origin, explicit = choice
            answer = ask147.answer(question, history, state, origin)
            answer["version"] = "HiMOAgent 151"
            if explicit:
                answer["memory"]["branch151"] = True
            return answer
        return previous(question, online, emit, history, chart)

    agent.run = run
    agent._branch151 = True
