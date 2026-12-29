"""Do not queue generative tasks when the composition answer always uses the existing public template."""

from functools import wraps


def install(agent):
    import research68

    if getattr(agent, "_plan346", False):
        return
    original = research68.Base.assemble

    @wraps(original)
    def assemble(self, q, p, cards, web, trace, history=(), focus=None):
        # Research.run in S68 replaces the design in this exact branch. Reuse
        # its verified fallback only when the original plan is available.
        if (
            self is agent
            and p.get("design")
            and p.get("genes")
            and cards
            and research68.has(
                q,
                "细胞组成|细胞比例|比例变|cell composition|cell.type proportion|abundance|cell fraction",
            )
        ):
            plan = research68.proposal(p, cards)
            if plan and plan.get("validation"):
                trace.append(dict(role="Composition design", status="template", count=1))
                return dict(design=plan)
        return original(self, q, p, cards, web, trace, history, focus)

    research68.Base.assemble = assemble
    agent._plan346 = True
