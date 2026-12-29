"""Recover the same tested donor models and original arm labels as the gene page."""

import re
import scoped71 as scope
import clinical70, donor71

NEW_GENE = re.compile(
    r"^(?:(?:换成|改为|换到|改看|那么|那)\s*)?([A-Za-z0-9_.-]+)\s*(?:呢|怎么样|如何)[？?。 ]*$|^(?:what about|how about|switch to|show)\s+([\w.-]+)\s*[? ]*$",
    re.I,
)
RELEVANT = re.compile(
    r"上升|降低|校正|差异|多少|统计|供者|哪些模型|哪个项目|结果|表达|比较|检验|有几个|\b(?:results?|contrasts?|studies|how many|p value|models?|effects?|summarize|summary|donors?|express\w*)\b",
    re.I,
)


def install(agent, catalog, genes):
    views = agent.views71
    current, validate0, context0, gene0 = views.respond, views.validate, views.context, views.gene
    names = {"class": frozenset(catalog["lineages"]), "subtype": frozenset(catalog["subtypes"])}

    def validate(v):
        if not (isinstance(v, dict) and v.get("kind") == "gene" and "cell84" in v):
            return validate0(v)
        scope.simple(v, scope.FIELDS["gene"] | {"cell84"})
        if v["cell84"] not in names.get(v["level"], ()):
            raise ValueError("Select a valid population and level")
        valid = validate0({k: x for k, x in v.items() if k != "cell84"})
        return dict(valid, cell84=v["cell84"])

    def context(v):
        label, link, ds = context0(v)
        if v.get("cell84"):
            label += " · " + v["cell84"]
        return label, link, ds

    def gene(v, zh, q=""):
        if "cell84" not in v:
            return gene0(v, zh, q)
        ids = set(v["ids"].split(",")) if v["ids"] else set()

        def keep(r):
            st = views.studies[str(r["id"])]
            return (
                r["label"] == v["cell84"]
                and r["level"] == v["level"]
                and (not ids or str(r["id"]) in ids)
                and (not v["tech"] or v["tech"] in st["modality"])
                and (not v["has"] or v["has"] in st["lineage"])
                and v["site70"] in ("any", r["site"] or r["tissue"])
                and v["pair70"] in ("any", "paired" if r["paired"] else "unpaired")
                and v["category"] in ("any", r["category"])
            )

        rows = [r for r in clinical70.query(dx=v["dx"], gene=v["gene"])["rows"] if keep(r)]

        def t(c, e):
            return c if zh else e

        title = (
            " · ".join(
                x
                for x in (
                    v["gene"],
                    v["cell84"],
                    views.dx[v["dx"]]["ab"] if v["dx"] else "",
                    v["site70"] if v["site70"] != "any" else "",
                )
                if x
            )
            + " · "
        )
        if not rows:
            n = sum(keep(r) for r in clinical70.catalog(dx=v["dx"]))
            msg = (
                t(
                    f"匹配的 {n} 个供者模型均未检验该基因。",
                    f"None of the {n} matching donor models tested this gene.",
                )
                if n
                else t("该筛选范围内没有对应的供者模型。", "No donor models match these filters.")
            )
            return title + msg, [], ""
        n = len(rows)
        studies = len({r["project"] for r in rows})
        tests = len({r["cid"] for r in rows})
        source = len({r["source"] for r in rows})
        hits = [r for r in rows if r["q"] is not None and r["q"] < 0.05]
        up = sum(r["effect"] > 0 for r in hits)
        down = sum(r["effect"] < 0 for r in hits)

        def count(n, one, many):
            return f"{n} {one if n == 1 else many}"

        coverage = ", ".join(
            [
                count(n, "model", "models"),
                count(tests, "contrast", "contrasts"),
                count(studies, "study", "studies"),
                count(source, "source", "sources"),
            ]
        )
        desc = t(
            f"{studies} 个项目、{source} 组来源的 {tests} 项比较共 {n} 个模型。相对各自参照组，{up} 个模型上调，{down} 个下调（模型内 BH q < 0.05）。",
            f"{coverage}. Higher expression in {up}, lower in {down} (within-model BH q < 0.05).",
        )
        if donor71.STAT.search(q):
            raw = sum(r["p"] is not None and r["p"] < 0.05 for r in rows)
            desc = (
                t(
                    f"原始 P < 0.05 有 {raw}/{n} 个模型，模型内 BH q < 0.05 有 {len(hits)}/{n} 个。",
                    f"{raw}/{n} passed raw P < 0.05 and {len(hits)}/{n} passed within-model BH q < 0.05. ",
                )
                + desc
            )
        if donor71.DONORS.search(q):
            desc = donor71._donors(rows, t) + t("。", ". ") + desc
        if len({r["category"] for r in rows}) > 1:
            desc += t(
                "各比较的研究问题不同，按原组别分别解读。",
                "Interpret each comparison by its original study arms.",
            )
        return title + desc, rows, ""

    def respond(q, v, history):
        if v.get("kind") != "gene" or "cell84" not in v:
            return current(q, v, history)
        question = re.sub(r"^(?:回到第\s*\d+\s*轮，|Back to turn \d+, )", "", q, flags=re.I).strip()
        if scope.blocked(q) or scope.CLINIC.search(q) or scope.OTHER.search(q):
            return
        switch = NEW_GENE.fullmatch(question) or re.fullmatch(
            r"(?:换成|改为|改看|换到)\s*([A-Za-z0-9_.-]+)\s*[？?。 ]*", question
        )
        if switch:
            sym = (switch[1] or switch[2]).rstrip(".").upper()
            if sym not in genes:
                return
            v = dict(v, gene=sym)
            question = "当前结果？" if re.search("[一-鿿]", q) else "Explain this view."
        # Markers in a subtype name are annotations, not a change of gene.
        query = re.sub(re.escape(v["cell84"]), " ", question, flags=re.I)
        p = agent.route(query)
        if p.tissues and v["site70"] != "any" and v["site70"] not in p.tissues:
            return
        if p.subtypes or set(p["populations"]) - {v["cell84"]}:
            return
        if (
            RELEVANT.search(query)
            and not p["diseases"]
            and not p.tissues
            and not p["populations"]
            and not p["genes"]
            and not scope.INTENT.search(query)
        ):
            query += " 当前结果" if re.search("[一-鿿]", question) else " in this view"
        result = current(query, v, history)
        if result:
            result["scope"]["populations"] = [v["cell84"]]
            result["version"] = "HiMOAgent 84"
        return result

    views.validate, views.context, views.gene, views.respond = validate, context, gene, respond
