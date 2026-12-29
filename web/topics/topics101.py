"""A self-contained turn can start a new topic and be its first source question."""

from sources89 import sources89 as sources


def install():
    original = sources.resolve
    if getattr(original, "topic101", False):
        return

    def resolve(a, q, h):
        resolved = original(a, q, h)
        if resolved or not h:
            return resolved
        if not sources.follow(a, q):
            return
        # Preserve the original 12-turn window and all hard barriers. Only
        # let the first fully specified question of the new topic seed it.
        for i in range(len(h) - 1, max(-1, len(h) - 13), -1):
            row = h[i]
            if not row.get("reset"):
                continue
            text = sources.free86.normalize(row["question"])
            if not text or sources.RESET.search(text) or not sources.source_question(a, text):
                return
            tail = [dict(row, reset=False), *h[i + 1 :]]
            task = original(a, q, tail)
            if task:
                kind, p, source, index = task
                return kind, p, source, index + i
            return

    resolve.topic101 = True
    sources.resolve = resolve
