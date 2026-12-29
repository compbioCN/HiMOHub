"""Keep each representative donor contrast tied to its own evidence ID.

The agent evidence rank, source selection and aggregate counts remain authoritative.
A single return card carries the cohort list per scope to avoid quadratic payloads.
The two legacy summarizers each receive one comparison per card.
"""

import numpy as np
from evidence65 import fmt, item, version15


def _extra_card(first, row, model, zh):
    # Reuse the same model index as the original retrieval and keep its precision.
    n = (
        str(model["n_case"]) + (" 对" if zh else " pairs")
        if model["paired"]
        else f"{model['n_case']} vs {model['n_ref']}"
    )
    msg = (
        f"{model['case']} − {model['ref']} · {model['tissue']} · {model['label']} · "
        + ("供者 " if zh else "donors ")
        + n
        + f". log₂FC = {model['effect']:.3f} (95% CI {model['lo']:.3f} – {model['hi']:.3f}), BH q = {fmt(model['q'])}."
    )
    return item(
        "Donor model",
        first["gene"] + " · " + model["project"].split("/")[-1],
        msg,
        row["url"],
        gene=first["gene"],
        model=model,
        disease=first["disease"],
        stats=first["stats"],
        matching_models=first["matching_models"],
        matching_projects=first["matching_projects"],
    )


def install(agent):
    if getattr(agent, "_evidence86", False):
        return agent
    collect, summarize = agent.donors, agent.result

    # Read only the additional contrasts from the same single-cell array used by
    # version15.effects. Avoid expanding and sorting the entire gene a second time.
    genes, metadata, offsets, indices, values = version15.model_index()
    ordinals = {r["key"]: i for i, r in enumerate(metadata)}

    def extra_model(gene, key):
        j = genes[gene]
        lo, hi = map(int, offsets[j : j + 2])
        ordinal = ordinals[key]
        # The index is normally sorted. Retain exact key lookup for legacy releases.
        which = indices[lo:hi]
        pos = int(np.searchsorted(which, ordinal))
        if pos == len(which) or which[pos] != ordinal:
            (pos,) = np.flatnonzero(which == ordinal)
        return metadata[ordinal] | dict(
            zip(("effect", "lo", "hi", "p", "q"), values[lo + pos].tolist())
        )

    def donors(p):
        original = list(collect(p))
        seen = set()
        cards = {
            (x["gene"], x["disease"], x["model"]["key"]): x
            for x in original
            if x["kind"] == "Donor model"
        }
        for card in original:
            if card["kind"] != "Donor model":
                yield card
                continue
            gene, stats = card["gene"], card["stats"]
            scope = (gene, card["disease"], tuple(x["key"] for x in stats["projects"]))
            if scope in seen:
                continue
            seen.add(scope)
            for j, row in enumerate(stats["projects"]):
                chosen = cards.get((gene, card["disease"], row["key"]))
                if chosen is None:
                    chosen = _extra_card(card, row, extra_model(gene, row["key"]), p["zh"])
                # Only the lead card needs the expandable list of all contrasts.
                yield chosen if j == 0 else dict(chosen, stats=dict(stats, projects=[]))

    def result(q, p, info, records):
        # A source can appear in two disease contexts with distinct model keys.
        # Do not allow the old (gene, project) lookup to alias these contexts.
        presented, ids, by_link = [], {}, {}
        rows = {
            (r["gene"], t["key"]): t
            for r in records
            if r["kind"] == "Donor model"
            for t in r["stats"]["projects"]
        }
        for card in records:
            if card["kind"] == "Donor model":
                stats = card["stats"]
                model = card["model"]
                key = (card["gene"], model["key"])
                row = rows[key]
                ids.setdefault(key, card["id"])
                by_link[card["url"]] = ids[key]
                presented.append(dict(card, stats=dict(stats, projects=[row])))
            else:
                presented.append(card)
        response = summarize(q, p, info, presented)
        if ids:
            for fact in response.get("evidence", []):
                if fact.get("url") in by_link:
                    fact["id"] = by_link[fact["url"]]
            used = response.get("ids", [])
            if (
                len(used) == len(ids)
                and len(set(used)) < len(used)
                and set(used) <= set(ids.values())
            ):
                response["ids"] = list(ids.values())
        return response

    agent.donors, agent.result = donors, result
    agent._evidence86 = True
    return agent
