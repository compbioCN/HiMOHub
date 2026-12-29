"""Normalize only known disease names affected by variable whitespace or dashes."""

import names96, re


def install(agent):
    if getattr(agent, "_spacing98", False):
        return
    forms = []
    for t in agent.dx.values():
        for title in (t["label"], t["disease"]):
            if not re.search(r"[ ‐‑–—-]", title):
                continue
            pattern = "".join(
                r"\s+" if ch == " " else "[‐‑–—-]" if ch in "-‐‑–—" else re.escape(ch)
                for ch in title
            )
            forms.append(
                (re.compile(r"(?<![A-Za-z0-9])" + pattern + r"(?![A-Za-z0-9])", re.I), title)
            )
    previous = names96.normal
    trigger = re.compile(r"\s{2,}|[^\S ]|[‐‑–—]|anca\s+相关血管炎", re.I)

    def normal(text):
        if trigger.search(text):
            for rx, name in forms:
                text = rx.sub(name, text)
        return previous(text)

    names96.normal = normal
    agent._spacing98 = True
