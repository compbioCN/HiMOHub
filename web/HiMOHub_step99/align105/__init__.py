"""Keep explicit donor overviews on the adjudicated disease-by-arm release.

Apply after the prior evidence wrappers. No change to the clinical registry,
the original effect estimates, exact-study, treatment or chart handlers.
"""

from collections import defaultdict
from itertools import zip_longest
import re

_OMIT = re.compile(
    r"排除|不含|去掉|剔除|反向|互换|非健康|假说|设计|药物|随访|疗效|治疗|配对|基线|"
    r"\b(?:unhealthy|exclu[ds]\w*|without|except|non[- ]?healthy|reverse|swap|inverted?|paired|unpaired|"
    r"design|hypothes\w*|therapy|treatment|placebo|lesional|follow[- ]?up|baseline|post[- ]treatment)\b",
    re.I,
)


def install(agent):
    if getattr(agent, "_align105", False):
        return agent
    import clinical70, scope85, agent70, immune69
    from evidence65 import fmt, item
    from immune69 import brief, loc, title

    old_donors, old_extra, old_result, old_study = (
        agent.donors,
        agent.extra,
        agent.result,
        agent.study,
    )

    def scope(p):
        """Only the donor overview. More specific routes have first refusal."""
        if (
            not p["diseases"]
            or len(p["genes"]) != 1
            or p["accessions"]
            or p["populations"]
            or p["probes"]
            or p["programs"]
            or p["design"]
            or p["marker"]
            or p["methyl"]
            or p["spatial"]
            or p.subtypes
            or p.fine
            or p.treatment
            or p.assays
            or p.unsupported_disease
            or p.unknown_program69
            or getattr(p, "groups79", None)
            or getattr(p, "excluded79", None)
            or getattr(p, "baseline79", False)
            or _OMIT.search(p.message69)
            or agent70.active(p, p.clinical70)
        ):
            return
        pair = getattr(p, "pair79", None)
        if pair:
            pairs, gene = pair
            if gene != p["genes"][0] or not all(not s or s in clinical70.SITES for _, s in pairs):
                return
            return pairs, True, True
        if (
            not p.want_donor
            or not (p.healthy or p.controls)
            or p.clinical70.kind not in ("control", "")
        ):
            return
        if immune69.question_type(p) or len(p.tissues) > 1:
            return
        site = next(iter(p.tissues), "")
        if site and site not in clinical70.SITES:
            return
        return tuple((code, site) for code in p["diseases"]), bool(p.healthy), False

    def select(p, s):
        pairs, healthy, _ = s
        gene = p["genes"][0]
        # A project may contribute separate arms to multiple diseases. Filtering
        # its catalogue tags first loses legitimate cohorts. Never infer the
        # disease from model keys, short names, secondary arms or study titles.
        output = []
        for code, site in pairs:
            diagnosis = agent.dx[code]["disease_id"]
            rows = clinical70.query(dx=diagnosis, site=site, gene=gene)["rows"]
            matches = [
                r
                for r in rows
                if r["level"] == "all"
                and r["category"] == "control"
                and r["dx"] == diagnosis
                and (not healthy or scope85.healthy(r))
            ]
            chosen = {}
            for r in sorted(matches, key=agent._rank):
                chosen.setdefault(r["source"] or r["project"], r)
            output.append((code, matches, list(chosen.values())))
        return output

    def donor_group(p, code, matches, chosen, pair):
        gene = p["genes"][0]
        disease = title(p, agent.dx[code])
        passed = [r for r in chosen if r["q"] is not None and r["q"] < 0.05]
        projects = [
            {
                k: r[k]
                for k in (
                    "project",
                    "case",
                    "ref",
                    "tissue",
                    "effect",
                    "q",
                    "source",
                    "label",
                    "n_case",
                    "n_ref",
                    "paired",
                    "key",
                    "url",
                    "dx",
                    "id",
                    "diagnosis_basis",
                )
            }
            for r in chosen
        ]
        stats = dict(
            sources=len(chosen),
            positive=sum(r["effect"] > 0 for r in chosen),
            negative=sum(r["effect"] < 0 for r in chosen),
            q05=len(passed),
            positive_q05=sum(r["effect"] > 0 for r in passed),
            negative_q05=sum(r["effect"] < 0 for r in passed),
        )
        counts = dict(
            matching_models=len(matches), matching_projects=len({r["project"] for r in matches})
        )
        for index, row in enumerate(chosen):
            # Use the exact emitted model URL and real study arm names. The
            # response's original card formats are consumed by later follow-ups.
            r = dict(row)
            common = dict(dx=r["dx"], representative105=True, **counts)
            if pair:
                measured = dict(r, disease=code, **stats)
                name = " · ".join([disease, loc(p, r["site"]), brief(r["project"])])
                finding = (
                    f"{gene} · {r['case']} vs {r['ref']} ({r['n_case']} vs {r['n_ref']}) · "
                    f"log₂FC {r['effect']:+.3g} (95% CI {r['lo']:.3g}, {r['hi']:.3g}) · P {fmt(r['p'])} · BH q {fmt(r['q'])}"
                )
                yield item("Matched controls", name, finding, r["url"], stats=measured, **common)
            else:
                counts_label = (
                    "供者 " if p["zh"] else "donors "
                ) + f"{r['n_case']} vs {r['n_ref']}"
                finding = (
                    f"{r['case']} − {r['ref']} · {r['tissue']} · {r['label']} · {counts_label}. "
                    f"log₂FC = {r['effect']:.3f} (95% CI {r['lo']:.3f} – {r['hi']:.3f}), BH q = {fmt(r['q'])}."
                )
                yield item(
                    "Donor model",
                    gene + " · " + r["project"].split("/")[-1],
                    finding,
                    r["url"],
                    gene=gene,
                    model=r,
                    disease=disease,
                    stats=dict(stats, projects=[] if index else projects),
                    **common,
                )

    def donors(p):
        s = scope(p)
        if not s or s[2]:
            yield from old_donors(p)
            return
        for group in select(p, s):
            yield from donor_group(p, *group, False)

    def extra(q, p):
        s = scope(p)
        if not s or not s[2]:
            yield from old_extra(q, p)
            return
        groups = [donor_group(p, *group, True) for group in select(p, s)]
        for pair in zip_longest(*groups):
            for card in pair:
                if card:
                    yield card

    def study(p, *args, **kwargs):
        s = scope(p)
        if not s or s[2]:
            yield from old_study(p, *args, **kwargs)
            return
        # Catalogue counts describe registry tags. They do not determine
        # attribution of donor contrasts from a joint study.
        for card in old_study(p, *args, **kwargs):
            if card["kind"] == "Catalogue":
                n = sum(card["assays"].values())
                card = dict(
                    card,
                    finding=(
                        f"目录登记 {n} 条检测记录，{card['sc']} 个单细胞或单核项目。"
                        if p["zh"]
                        else f"Registry tags cover {n} assay records and {card['sc']} single-cell or single-nucleus projects."
                    ),
                )
                card.pop("matching_models", None)
            yield card

    def result(q, p, info, records):
        summary = old_result(q, p, info, records)
        s = scope(p)
        if not s:
            return summary
        # The prior summary can omit diseases without any matching models,
        # merge two labels, or truncate evidence to its first few cards.
        cards = [r for r in records if r.get("representative105")]
        if not cards:
            return summary
        pairs, healthy, pair = s
        bydx = defaultdict(list)
        for card in cards:
            bydx[card["dx"]].append(card)
        changed = dict(summary)
        if not pair and len(pairs) > 1:
            lines = []
            for code, site in pairs:
                dx = agent.dx[code]
                label = title(p, dx) + (" · " + loc(p, site) if site else "")
                group = bydx[dx["disease_id"]]
                if not group:
                    lines.append(
                        label + (" 无匹配模型。" if p["zh"] else " has no matching donor model.")
                    )
                    continue
                x = group[0]["stats"]
                if len(group) == 1:
                    r = group[0]["model"]
                    lines.append(
                        label
                        + f" · {r['case']} vs {r['ref']} · log₂FC {r['effect']:+.3g}, BH q = {fmt(r['q'])}."
                    )
                else:
                    lines.append(
                        label
                        + (
                            " · "
                            + (
                                f"{x['sources']} 组来源，{x['positive']} 组升高、{x['negative']} 组降低，"
                                f"其中分别有 {x['positive_q05']} 组和 {x['negative_q05']} 组通过 BH 校正。"
                                if p["zh"]
                                else f"{x['sources']} sources, {x['positive']} higher and {x['negative']} lower, "
                                f"with {x['positive_q05']} and {x['negative_q05']} passing BH correction, respectively."
                            )
                        )
                    )
            ref = (
                ("健康对照" if p["zh"] else "healthy controls")
                if healthy
                else ("研究对照" if p["zh"] else "study controls")
            )
            changed["answer"] = (
                p["genes"][0]
                + (" 相较" + ref + "。" if p["zh"] else " versus " + ref + ". ")
                + " ".join(lines)
            )
        # All references must be resolvable to the same unique evidence ID,
        # including two disease arms from one study. Keep display length.
        changed["ids"] = [r["id"] for r in cards]
        links = {r["url"]: r for r in cards}
        facts = [
            dict(f, id=links[f["url"]]["id"])
            for f in changed.get("evidence", ())
            if f.get("url") in links
        ]
        if not facts:
            facts = [
                dict(id=r["id"], label=r["title"], url=r["url"], text=r["finding"])
                for r in cards[:4]
            ]
        changed["evidence"] = facts
        return changed

    agent.donors, agent.extra, agent.study, agent.result = donors, extra, study, result
    agent._align105 = True
    return agent
