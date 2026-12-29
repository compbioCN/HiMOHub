"""The catalogue contains a full-width slash, normalized to ASCII by chat input."""

import re, names96


def install(agent):
    if not getattr(agent, "_slash97", False):
        names96.aliases = (
            (re.compile(r"间质性膀胱炎\s*[/／]\s*膀胱疼痛综合征"), " IC "),
        ) + names96.aliases
        agent._slash97 = True
