"""Use the same section catalog after an explicit restart as in a fresh chat."""

from functools import wraps
import context341
import space340


def install():
    if getattr(space340.resolve, "reset341", False):
        return
    original = space340.resolve
    reset = context341.RESET

    @wraps(original)
    def resolve(question, history, catalog):
        if reset.match(question):
            return original(reset.sub("", question, count=1), [], catalog)
        offset = 0
        for i in range(len(history) - 1, max(-1, len(history) - 25), -1):
            turn = history[i]
            if not isinstance(turn, dict) or not isinstance(turn.get("question"), str):
                break
            if reset.match(turn["question"]):
                offset = i
                history = [
                    dict(turn, question=reset.sub("", turn["question"], count=1)),
                    *history[i + 1 :],
                ]
                break
            if turn.get("reset"):
                break
        req, start = original(question, history, catalog)
        return req, start + offset if start else 0

    resolve.reset341 = True
    space340.resolve = resolve
